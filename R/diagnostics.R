# Analytical benchmarks, Euler-Lotka renewal solver, Grant (2023) parity checks,
# IBM realized growth estimation, and verification assertion helpers.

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

# Solve 1 = sum_a l_a * m_a * lambda^(-(a + delay_years)) on post-breeding schedule,
# where maternal contribution at age index i occurs at exact total time (a + delay_years).
exact_renewal_lambda <- function(schedule, delay_years = 7 / 12) {
  f_tab <- schedule$female
  s <- f_tab$p_surv
  m <- f_tab$daughters_per_female
  n <- length(s)
  # Post-breeding cohort contribution for mother surviving age (a-1)->a and reproducing at a:
  # Effective cohort age = a + delay_years, survivorship through age a = prod(s[1:a])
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
  s_egg <- exp(-(2 / 3) * 0.59) # = 0.6748038 (Grant Table 1 / Section 7.1)
  m_female_eggs <- 9.0 * f_ref$p_mature # 18 eggs/yr * 0.5 female = 9 female eggs

  # Historical 15x15 RAMAS matrix: state 1 = egg; states 2..15 = ages 0..13;
  # Grant's erroneous post-breeding indexing f_a = S_a * m_a (including uncapped s13)
  l15 <- matrix(0, nrow = 15L, ncol = 15L)
  l15[2L, 1L] <- s_egg
  for (i in 1:13) {
    l15[i + 2L, i + 1L] <- g_s[i]
  }
  l15[1L, 2:15] <- g_s * m_female_eggs
  lam_hist <- Re(eigen(l15, only.values = TRUE)$values[1L])
  r0_hist <- sum(c(1, cumprod(c(s_egg, g_s[1:13]))) * c(0, g_s * m_female_eggs))

  # Corrected collapsed post-breeding 14x14 schedule (removing indexing error & egg dead-time)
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
