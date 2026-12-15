# Bounded, explicitly enumerated alternatives. No optimiser or interpolation
# of population trajectories. Duplicate biological settings are projected once.
v1_limits <- function(ctx, key) {
  df <- ctx$bundle$param_table
  i <- match(key, df$parameter)
  if (is.na(i)) stop("Missing evidence row for ", key)
  c(df$plausible_min[i], df$plausible_max[i])
}

v1_point <- function(ctx, hyp = "H0", ...) {
  stopifnot(length(hyp) == 1L, hyp %in% .V1_HYPOTHESES)
  p <- ctx$bundle$params
  z <- data.frame(hyp = hyp, egg_half = if (hyp %in% c("HE","HX")) p$do_egg_half_surv_pct else NA_real_,
                  juv_half = if (hyp == "HJ") p$v1_juv_half_pct else NA_real_,
                  excess = if (hyp %in% c("HA","HX")) p$v1_acute_excess else 0,
                  move = if (hyp == "HM") p$v1_move_beta else 0,
                  pulse = if (hyp == "HX") p$v1_cohort_boost else 1,
                  q_do = if (hyp == "HQ") p$v1_q_do_beta else 0,
                  q_spring = if (hyp %in% c("HQ","HX")) p$v1_q_spring_beta else 0,
                  q_small = if (hyp == "HQ") p$v1_q_small_beta else 0,
                  l50 = p$cpue_selectivity_l50_mm)
  repl <- list(...)
  if (length(repl) && (is.null(names(repl)) || !all(names(repl) %in% names(z))))
    stop("Unknown V1 point override")
  for (nm in names(repl)) z[[nm]] <- repl[[nm]]
  z
}

# Equal prior mass at each discrete level within a mechanism. A refinement
# adds midpoints. The fixed-slope benchmark and the joint selection model
# share the same grid of population mechanisms.
v1_grid <- function(ctx, hyp, fixed_l50 = NULL, refine = FALSE, small = FALSE,
                    pulse = TRUE, reverse_move = FALSE, slopes = NULL, backgrounds = FALSE) {
  linear <- function(key, intervals) {
    b <- v1_limits(ctx, key)
    seq(b[1], b[2], length.out = 1L + intervals)
  }
  lv <- as.list(v1_point(ctx, hyp))
  lv$l50 <- linear("cpue_selectivity_l50_mm", 14L)
  if (!is.null(slopes)) lv$slope <- slopes
  if (backgrounds) lv$replacement <- c(0, 1)
  if (hyp %in% c("HE","HX")) lv$egg_half <- linear("do_egg_half_surv_pct", if (hyp == "HE") 10L else 5L)
  if (hyp == "HJ") lv$juv_half <- linear("v1_juv_half_pct", 14L)
  if (hyp %in% c("HA","HX")) lv$excess <- linear("v1_acute_excess", if (hyp == "HA") 10L else 5L)
  if (hyp == "HM") {
    lv$move <- linear("v1_move_beta", 10L)
    if (reverse_move) lv$move <- -lv$move
  }
  if (hyp == "HQ") {
    lv$q_do <- sort(c(0, linear("v1_q_do_beta", 4L)))
    lv$q_small <- linear("v1_q_small_beta", 4L)
  }
  if (hyp %in% c("HQ", "HX")) lv$q_spring <- sort(c(0, linear("v1_q_spring_beta", 3L)))
  if (hyp == "HX" && pulse) lv$pulse <- linear("v1_cohort_boost", 2L)
  if (small) lv <- lapply(lv, function(x) if (length(x) > 3L) x[c(1, ceiling(length(x)/2), length(x))] else x)
  if (refine) lv <- lapply(lv, function(x) {
    if (length(x) < 2L) return(x)
    sort(c(x, x[-length(x)] + diff(x)/2))
  })
  if (backgrounds) lv$replacement <- c(0, 1)
  if (!is.null(fixed_l50)) lv$l50 <- fixed_l50
  do.call(expand.grid, c(lv, list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)))
}

v1_library <- function(ctx, hyp, cfg = v1_obs_config(ctx), window_end = 4L, grid = NULL, ...) {
  if (is.null(grid)) grid <- v1_grid(ctx, hyp, ...)
  stopifnot(nrow(grid) >= 1L, all(grid$hyp == hyp), !anyDuplicated(grid))
  state_vars <- c("egg_half", "juv_half", "excess", "move", "pulse")
  if ("replacement" %in% names(grid)) {
    stopifnot(all(grid$replacement %in% 0:1))
    state_vars <- c(state_vars, "replacement")
    alt <- v1_replacement(ctx)
  }
  # paste preserves NA as an inactive mechanism rather than dropping rows
  key <- do.call(paste, grid[state_vars])
  id <- match(key, unique(key))
  first <- which(!duplicated(key))
  n <- nrow(grid)
  fields <- c("vulnerable", "juvenile", "wha", "female", "j_th", "j_other", "j_wha", "wha_all","th_all",
              "spring_winter")
  p <- setNames(lapply(fields, function(x) matrix(NA_real_, n, 6L)), fields)
  summaries <- vector("list", length(first))
  previous <- NULL
  for (k in seq_along(first)) {
    idx <- which(id == k)
    z <- grid[first[k], ]
    use <- if (isTRUE(z$replacement == 1)) alt else ctx
    proj <- v1_latent(use, z, window_end)
    if (cfg$independent_tags) proj$tel <- v1_tag_survival(use, z$excess, window_end)
    retention <- if ("slope" %in% names(grid)) grid$slope[idx] else rep(cfg$slope, length(idx))
    pair <- paste(grid$l50[idx], retention)
    combos <- which(!duplicated(pair))
    if (!identical(previous, pair[combos])) {
      previous <- pair[combos]
      retained <- v1_retention(ctx$tl, grid$l50[idx[combos]], retention[combos],
                               cfg$size_step, cfg$length_cv)
    }
    sel <- v1_select(ctx, proj, grid$l50[idx[combos]], cfg, retention[combos], retained)
    response <- do.call(paste, grid[idx, c("q_do", "q_spring", "q_small")])
    for (g in unique(response)) {
      ii <- idx[response == g]
      r <- grid[ii[1], ]
      out <- v1_survey(ctx, sel, cfg, r$q_do, r$q_spring, r$q_small)
      jj <- match(pair[response == g], pair[combos])
      for (nm in fields) p[[nm]][ii, ] <- out[[nm]][jj, , drop = FALSE]
    }
    summaries[[k]] <- proj[c("annual","tel","n14")]
  }
  tel <- t(vapply(summaries, function(x) log(x$tel) / .v1_days, numeric(12)))
  if (any(!is.finite(tel)) || any(tel >= 0)) stop("Invalid daily survival")
  # Expected filtered counts per unit of reference catch rate. This
  # reparameterisation breaks the abundance/catchability ridge explicitly.
  rel <- p$vulnerable / p$vulnerable[, 1]
  mu <- sweep(rel, 2L, v1_exposure(ctx, cfg$soak), "*")
  stopifnot(all(is.finite(mu)), all(mu > 0), all(p$wha > 0 & p$wha < 1),
            all(p$juvenile > 0 & p$juvenile < 1))
  list(hyp = hyp, z = grid, state = id, cfg = cfg, window_end = window_end,
       summaries = summaries, pred = p, mu = mu,
       log_s = tel, log_fail = log(-expm1(tel)),
       log_j = log(p$juvenile), log_ad = log1p(-p$juvenile),
       alpha = p$wha * cfg$phi, beta = (1-p$wha) * cfg$phi,
       lbeta0 = if (is.finite(cfg$phi)) lbeta(p$wha * cfg$phi, (1-p$wha) * cfg$phi) else NULL,
       rate_bounds = v1_limits(ctx, "v1_cpue_anchor"))
}

v1_row <- function(lib, i) {
  stopifnot(length(i) == 1, i >= 1, i <= nrow(lib$z))
  c(lapply(lib$pred, function(m) unname(m[i, ])), lib$summaries[[lib$state[i]]])
}

v1_libraries <- function(ctx, ..., hyps = .V1_HYPOTHESES) {
  setNames(lapply(hyps, function(h) v1_library(ctx, h, ...)), hyps)
}
