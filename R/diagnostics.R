# Analytical benchmarks, Euler-Lotka renewal solver, Grant (2023) parity checks,
# IBM realized growth estimation, independent capsule conservation audit, and assertion helpers.

exact_life_table <- function(schedule, timing = "post_breeding", plus_group = FALSE) {
  f_tab <- schedule$female
  lt <- OpenPVA::life_table_metrics(
    survival = f_tab$p_surv,
    fecundity = f_tab$daughters_per_female,
    timing = timing,
    plus_group = plus_group
  )
  lt$J <- schedule$params$J
  lt$C <- schedule$params$C
  lt$L4 <- schedule$params$L4
  lt
}

# Exact break-even egg survival improvement delta_H* for 100 mature females vs 40 age-1 releases
breakeven_egg_improvement <- function(E, S0, n_mat_females = 100, b = 0.85, n_rel = 40, s_rel = 0.70) {
  (0.5 * n_rel * s_rel) / (n_mat_females * b * E * 0.5 * S0)
}

exact_renewal_lambda <- function(schedule, delay_years = 7 / 12) {
  f_tab <- schedule$female
  s <- f_tab$p_surv
  m <- f_tab$daughters_per_female
  n <- length(s)
  a_idx <- seq_len(n - 1L)
  l_a <- cumprod(s[a_idx])
  m_next <- m[a_idx + 1L]
  k_term <- l_a * m_next
  t_eff <- as.numeric(a_idx) + as.numeric(delay_years)
  keep <- k_term > 0
  k_term <- k_term[keep]
  t_eff <- t_eff[keep]

  r0 <- sum(k_term)
  f_el <- function(lam) sum(k_term * lam^(-t_eff)) - 1
  lam <- stats::uniroot(f_el, interval = c(0.1, 5.0), tol = 1e-13)$root
  list(R0 = r0, lambda = lam, r = log(lam), delay_years = delay_years)
}

grant2023_parity_check <- function(rates_table) {
  f_ref <- rates_table[rates_table$sex == "F", , drop = FALSE]
  f_ref <- f_ref[order(f_ref$age_min), , drop = FALSE]
  g_s <- f_ref$grant2023_p_surv_uncapped
  s_egg <- exp(-(2 / 3) * 0.59)
  m_female_eggs <- 9.0 * f_ref$p_mature

  l15 <- matrix(0, nrow = 15L, ncol = 15L)
  l15[2L, 1L] <- s_egg
  for (i in 1:13) {
    l15[i + 2L, i + 1L] <- g_s[i]
  }
  l15[1L, 2:15] <- g_s * m_female_eggs
  lam_hist <- Re(eigen(l15, only.values = TRUE)$values[1L])
  r0_hist <- sum(c(1, cumprod(c(s_egg, g_s[1:13]))) * c(0, g_s * m_female_eggs))

  g_s_cap <- c(g_s[1:13], 0)
  col <- OpenPVA::life_table_metrics(
    survival = g_s_cap,
    fecundity = m_female_eggs * s_egg,
    timing = "post_breeding",
    plus_group = FALSE
  )

  list(
    historical = list(R0 = r0_hist, lambda = lam_hist, r = log(lam_hist)),
    corrected_collapsed = list(R0 = col$R0, lambda = col$lambda, r = col$r)
  )
}

estimate_ibm_growth_rate <- function(
    census_df,
    t_min_years = 2,
    t_max_years = NULL,
    dt_years = 1,
    n_col = "n_alive") {
  df <- census_df
  if ("phase" %in% names(df)) {
    df <- df[df$phase == "interval", , drop = FALSE]
  }
  df$year <- (as.numeric(df$time) + 1.0) * as.numeric(dt_years)
  if (is.null(t_max_years)) t_max_years <- max(df$year)
  df <- df[df$year >= t_min_years - 1e-9 & df$year <= t_max_years + 1e-9, , drop = FALSE]
  runs <- sort(unique(df$run))
  r_rep <- vapply(runs, function(r_id) {
    sub <- df[df$run == r_id, , drop = FALSE]
    sub <- sub[order(sub$year), , drop = FALSE]
    fit <- stats::lm(log(sub[[n_col]]) ~ sub$year)
    unname(stats::coef(fit)[2L])
  }, numeric(1))

  n_reps <- length(r_rep)
  mean_r <- mean(r_rep)
  mcse <- if (n_reps > 1L) stats::sd(r_rep) / sqrt(n_reps) else NA_real_

  list(
    mean_r = mean_r,
    mcse_r = mcse,
    mean_lambda = exp(mean_r),
    per_run_r = r_rep,
    n_runs = n_reps,
    window_years = c(t_min_years, t_max_years)
  )
}

# Verify exact capsule-pool conservation across capsule_incubation_hatch & oviposition
# events (before/died/hatched/laid/after + inter-step continuity + initial inventory match).
verify_capsule_accounting <- function(result, init_n_capsules = NULL) {
  ev <- result$events
  if (is.null(ev) || !nrow(ev)) {
    stop("result$events is required for verify_capsule_accounting()", call. = FALSE)
  }
  cap_types <- c(
    "capsule_before_hatch", "capsule_died", "capsule_hatched", "capsule_after_hatch",
    "capsule_before_ovi", "capsule_laid", "capsule_after_ovi"
  )
  ev_sub <- ev[ev$phase == "interval" & ev$event_type %in% cap_types, , drop = FALSE]
  runs <- sort(unique(ev$run[ev$phase == "interval"]))
  times <- sort(unique(ev$time[ev$phase == "interval"]))

  # Map living births recorded in OpenPVA population accounting per (run, time)
  births_ev <- ev[ev$phase == "interval" & ev$event_type == "birth" &
                    ev$process_name == "capsule_incubation_hatch", , drop = FALSE]

  get_val <- function(df, r, t, tp) {
    m <- df$value[df$run == r & df$time == t & df$event_type == tp]
    if (!length(m)) 0 else sum(m)
  }

  get_init_caps <- function(r_idx) {
    if (!is.null(init_n_capsules)) {
      if (length(init_n_capsules) == 1L) return(as.numeric(init_n_capsules))
      return(as.numeric(init_n_capsules[r_idx]))
    }
    if (!is.null(result$census) && "n_capsules" %in% names(result$census)) {
      ic <- result$census$n_capsules[result$census$phase == "initial" & result$census$run == r_idx]
      if (length(ic)) return(as.numeric(ic[[1L]]))
    }
    stop("Initial capsule inventory required for step-0 continuity check", call. = FALSE)
  }

  rows <- list()
  for (r in runs) {
    ev_r <- ev_sub[ev_sub$run == r, , drop = FALSE]
    br_r <- births_ev[births_ev$run == r, , drop = FALSE]
    prev_end <- get_init_caps(r)
    for (t in times) {
      b_h <- get_val(ev_r, r, t, "capsule_before_hatch")
      d_h <- get_val(ev_r, r, t, "capsule_died")
      h_h <- get_val(ev_r, r, t, "capsule_hatched")
      a_h <- get_val(ev_r, r, t, "capsule_after_hatch")
      b_o <- get_val(ev_r, r, t, "capsule_before_ovi")
      l_o <- get_val(ev_r, r, t, "capsule_laid")
      a_o <- get_val(ev_r, r, t, "capsule_after_ovi")
      pop_b <- if (nrow(br_r)) sum(br_r$value[br_r$time == t]) else 0

      res_hatch <- a_h - (b_h - d_h - h_h)
      res_handoff <- b_o - a_h
      res_ovi <- a_o - (b_o + l_o)
      res_cont <- b_h - prev_end
      res_birth <- h_h - pop_b
      prev_end <- a_o

      ok <- all(c(res_hatch, res_handoff, res_ovi, res_cont, res_birth) == 0) &&
        min(b_h, d_h, h_h, a_h, b_o, l_o, a_o) >= 0

      rows[[length(rows) + 1L]] <- data.frame(
        run = r, time = t,
        before_hatch = b_h, died = d_h, hatched = h_h, after_hatch = a_h,
        laid = l_o, after_ovi = a_o,
        res_hatch = res_hatch, res_handoff = res_handoff,
        res_ovi = res_ovi, res_cont = res_cont, res_birth = res_birth,
        reconciled = ok,
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

assert_check <- function(id, name, passed, observed, expected, tolerance, detail = "") {
  ok <- isTRUE(passed)
  status <- if (ok) "PASS" else "FAIL"
  cat(sprintf("[%s] %s (%s): %s\n", status, id, name, detail))
  data.frame(
    id = id,
    name = name,
    status = status,
    passed = ok,
    observed = as.character(observed),
    expected = as.character(expected),
    tolerance = as.character(tolerance),
    detail = detail,
    stringsAsFactors = FALSE
  )
}
