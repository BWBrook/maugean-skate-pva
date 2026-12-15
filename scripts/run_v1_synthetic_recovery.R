#!/usr/bin/env Rscript
# Phase 3C.1 Synthetic Hypothesis-Recovery, Predictive Calibration & Non-Circular GOF Rejection Benchmark
# Strictly synthetic data generated from true mechanistic parameterisations (zero fitting to real 2014-2025 catches).

suppressPackageStartupMessages({
  library(parallel)
})

source("R/parameters.R")
source("R/diagnostics.R")
source("R/harbour_physics.R")
source("R/environment_tapes.R")
source("R/model_seasonal.R")
source("R/historical_v1.R")

dir.create("outputs/v1_synthetic", recursive = TRUE, showWarnings = FALSE)

bundle <- load_skate_parameters()
forcing <- load_v1_monthly_forcing()
ctx <- .build_v1_static_context(bundle, forcing)

hyps <- c("H0", "HE", "HJ", "HA", "HM", "HQ", "HX")
true_thetas <- list(
  H0 = c(log_n2005 = log(1800), log_q0 = log(0.00018)),
  HE = c(log_n2005 = log(1800), log_q0 = log(0.00018), do_egg_half = 38.0),
  HJ = c(log_n2005 = log(1800), log_q0 = log(0.00018), do_juv_half = 36.0),
  HA = c(log_n2005 = log(1800), log_q0 = log(0.00018), logit_cat2019 = stats::qlogis(0.39)),
  HM = c(log_n2005 = log(1800), log_q0 = log(0.00018), beta_move = 0.12),
  HQ = c(log_n2005 = log(1800), log_q0 = log(0.00018), beta_q_do = 0.70, beta_q_spring = 0.45),
  HX = c(log_n2005 = log(1800), log_q0 = log(0.00018), do_egg_half = 38.0, logit_cat2019 = stats::qlogis(0.39), beta_q_spring = 0.45)
)

M_rep <- 20L
B_boot <- 100L
nb_disp_k <- 6.0
n_cores <- min(4L, max(1L, parallel::detectCores() - 1L))

cat(sprintf("Starting Phase 3C.1 synthetic recovery: %d hypotheses x %d reps = %d datasets (%d full fits) on %d cores...\n",
            length(hyps), M_rep, length(hyps) * M_rep, length(hyps) * M_rep * length(hyps), n_cores))
t_start <- proc.time()[3]

# Fast synthetic GOF bootstrap threshold from fitted sim_hat (zero refit, with df ratio adjustment)
boot_gof_quantile <- function(sim_hat, obs_ref_tel, ctx, k_par, B = 100L, seed = 1L) {
  set.seed(as.integer(seed))
  devs <- numeric(B)
  p_juv <- pmin(0.99, pmax(0.01, sim_hat$pred_juv_share))
  p_sp <- sim_hat$pred_spatial_shares
  sd_log_n0 <- (log(6247) - log(1827)) / (2 * 1.96)
  h_ad <- -log(pmax(1e-6, pmin(1 - 1e-6, sim_hat$ad_surv_2018_2019)))
  h_cens_mo <- -log(1 - 7 / 25) / 12.0
  n_len <- c(161L, 44L, 24L, 50L, 99L, 104L)
  sp_tot <- c(163L, 45L, 25L, 57L, 102L, 105L)
  days_max_i <- ifelse(ctx$tel_df$release_date >= "2018-11-17", 344L, 348L)

  for (b in seq_len(B)) {
    y_c <- stats::rnbinom(6L, size = nb_disp_k, mu = pmax(0.5, sim_hat$pred_cpue_catches))
    k_j <- stats::rbinom(6L, size = n_len, prob = p_juv)
    sp_d <- t(vapply(1:6, function(i) as.integer(stats::rmultinom(1L, size = sp_tot[i], prob = p_sp[i, ])), integer(3L)))
    wha_s <- round(sp_d[, 3L] / sp_tot, 2)
    th_s <- round(sp_d[, 1L] / sp_tot, 2)
    chao_n <- exp(stats::rnorm(1L, mean = log(max(100, sim_hat$pred_n_2014)), sd = sd_log_n0))

    syn_days <- integer(nrow(ctx$tel_df))
    syn_fate <- character(nrow(ctx$tel_df))
    for (i in seq_len(nrow(ctx$tel_df))) {
      alive <- TRUE
      for (mo_k in 1:12) {
        t_d <- stats::rexp(1L, rate = max(1e-6, h_ad[mo_k]))
        t_c <- stats::rexp(1L, rate = h_cens_mo)
        if (min(t_d, t_c) < 1.0) {
          syn_days[i] <- min(days_max_i[i], max(1L, as.integer(round(((mo_k - 1L) + min(t_d, t_c)) * (348 / 12)))))
          syn_fate[i] <- if (t_d <= t_c) "dead" else "exited_censored"
          alive <- FALSE
          break
        }
      }
      if (alive) {
        syn_days[i] <- days_max_i[i]
        syn_fate[i] <- "survived"
      }
    }
    tel_b <- ctx$tel_df
    tel_b$followup_days <- syn_days
    tel_b$fate <- syn_fate
    obs_b <- list(
      cpue_catches = y_c, length_sample_n = n_len, juveniles_lt600mm_n = k_j,
      spatial_catch_total = sp_tot, wha_raw_catch_share = wha_s, th_raw_catch_share = th_s,
      chao_n_2014 = chao_n, tel_df = tel_b
    )
    devs[b] <- v1_gof_deviance(sim_hat, obs_b, ctx, eval_years_idx = 1:6, include_telemetry = TRUE, nb_disp_k = nb_disp_k)$total_deviance
  }
  # Finite-sample effective degrees of freedom adjustment (plugin E[dev] ~ df_tot, refit E[dev] ~ df_tot - k_par)
  df_tot <- 25.0 # 6 cpue + 6 juv + 12 spatial + 1 chao + 1 tel (approx 25 effective df)
  q95_raw <- as.numeric(stats::quantile(devs, probs = 0.95, names = FALSE))
  q95_df_adj <- q95_raw * max(0.5, (df_tot - k_par) / df_tot)
  list(q95_raw = q95_raw, q95_df_adj = q95_df_adj)
}

run_one_dataset <- function(task_idx) {
  ti <- ((task_idx - 1L) %/% M_rep) + 1L
  rep_i <- ((task_idx - 1L) %% M_rep) + 1L
  true_hyp <- hyps[ti]
  true_par <- true_thetas[[true_hyp]]
  seed_i <- 10000L * ti + rep_i
  syn_ds <- simulate_synthetic_v1_dataset(ctx, true_hyp = true_hyp, true_theta = true_par, nb_disp_k = nb_disp_k, seed = seed_i)

  fits <- vector("list", length(hyps))
  names(fits) <- hyps
  aiccs <- numeric(length(hyps)); names(aiccs) <- hyps
  convs <- integer(length(hyps)); names(convs) <- hyps
  devs <- numeric(length(hyps)); names(devs) <- hyps
  q95_raw <- numeric(length(hyps)); names(q95_raw) <- hyps
  q95_adj <- numeric(length(hyps)); names(q95_adj) <- hyps

  for (j in seq_along(hyps)) {
    cand_h <- hyps[j]
    fj <- fit_v1_hypothesis(ctx, syn_ds, cand_h, eval_years_idx = 1:6, include_telemetry = TRUE,
                            include_full_sample_aux = TRUE, nb_disp_k = nb_disp_k)
    fits[[cand_h]] <- fj
    aiccs[j] <- fj$aicc
    convs[j] <- fj$convergence
    devs[j] <- v1_gof_deviance(fj$sim_hat, syn_ds, ctx, eval_years_idx = 1:6, include_telemetry = TRUE, nb_disp_k = nb_disp_k)$total_deviance
    bq <- boot_gof_quantile(fj$sim_hat, syn_ds$tel_df, ctx, k_par = fj$k_par, B = B_boot, seed = seed_i * 10L + j)
    q95_raw[j] <- bq$q95_raw
    q95_adj[j] <- bq$q95_df_adj
  }

  min_aicc <- min(aiccs)
  delta_aicc <- aiccs - min_aicc
  w_raw <- exp(-0.5 * delta_aicc)
  akaike_w <- w_raw / sum(w_raw)
  best_hyp <- hyps[which.min(aiccs)]

  # Holdout 2014-2022 -> 2023-2025 predictive calibration (true hyp + full-AICc winner on 2014-2022)
  fit_hold_true <- fit_v1_hypothesis(ctx, syn_ds, true_hyp, eval_years_idx = 1:3, include_telemetry = TRUE,
                                     include_full_sample_aux = FALSE, nb_disp_k = nb_disp_k)
  if (best_hyp == true_hyp) {
    fit_hold_best <- fit_hold_true
  } else {
    fit_hold_best <- fit_v1_hypothesis(ctx, syn_ds, best_hyp, eval_years_idx = 1:3, include_telemetry = TRUE,
                                       include_full_sample_aux = FALSE, nb_disp_k = nb_disp_k)
  }

  eval_holdout_cov <- function(sim_f) {
    idx_h <- 4:6
    # NB 95% PI for CPUE catches
    mu_h <- pmax(1e-6, sim_f$pred_cpue_catches[idx_h])
    lo_c <- stats::qnbinom(0.025, size = nb_disp_k, mu = mu_h)
    hi_c <- stats::qnbinom(0.975, size = nb_disp_k, mu = mu_h)
    cov_c <- (syn_ds$cpue_catches[idx_h] >= lo_c) & (syn_ds$cpue_catches[idx_h] <= hi_c)

    # Binomial 95% PI for juvenile <600 mm count
    n_h <- syn_ds$length_sample_n[idx_h]
    p_jh <- pmin(1 - 1e-6, pmax(1e-6, sim_f$pred_juv_share[idx_h]))
    lo_j <- stats::qbinom(0.025, size = n_h, prob = p_jh)
    hi_j <- stats::qbinom(0.975, size = n_h, prob = p_jh)
    cov_j <- (syn_ds$juveniles_lt600mm_n[idx_h] >= lo_j) & (syn_ds$juveniles_lt600mm_n[idx_h] <= hi_j)

    # Binomial/Multinomial 95% PI for rounded WHA share
    n_sh <- syn_ds$spatial_catch_total[idx_h]
    p_wh <- pmin(1 - 1e-6, pmax(1e-6, sim_f$pred_wha_share[idx_h]))
    lo_w <- round(stats::qbinom(0.025, size = n_sh, prob = p_wh) / n_sh, 2) - 1e-9
    hi_w <- round(stats::qbinom(0.975, size = n_sh, prob = p_wh) / n_sh, 2) + 1e-9
    cov_w <- (syn_ds$wha_raw_catch_share[idx_h] >= lo_w) & (syn_ds$wha_raw_catch_share[idx_h] <= hi_w)

    c(cpue_cov = mean(cov_c), juv_cov = mean(cov_j), wha_cov = mean(cov_w))
  }

  cov_true <- eval_holdout_cov(fit_hold_true$sim_hat)
  cov_best <- eval_holdout_cov(fit_hold_best$sim_hat)

  list(
    true_hyp = true_hyp,
    rep_i = rep_i,
    best_hyp = best_hyp,
    aiccs = aiccs,
    delta_aicc = delta_aicc,
    akaike_w = akaike_w,
    convs = convs,
    devs = devs,
    q95_raw = q95_raw,
    q95_adj = q95_adj,
    matched_theta_hat = fits[[true_hyp]]$theta_hat,
    cov_true = cov_true,
    cov_best = cov_best
  )
}

n_tasks <- length(hyps) * M_rep
res_list <- parallel::mclapply(seq_len(n_tasks), run_one_dataset, mc.cores = n_cores)

elapsed <- proc.time()[3] - t_start
cat(sprintf("Completed %d datasets (%d full fits) in %.1f s.\n", n_tasks, n_tasks * length(hyps), elapsed))

# 1. Confusion Matrix & Multi-Model Survival-Set Matrix (Delta AICc <= 4)
conf_mat <- matrix(0, nrow = length(hyps), ncol = length(hyps), dimnames = list(hyps, hyps))
surv_mat <- matrix(0, nrow = length(hyps), ncol = length(hyps), dimnames = list(hyps, hyps))
w_mat <- matrix(0, nrow = length(hyps), ncol = length(hyps), dimnames = list(hyps, hyps))
total_conv <- 0L; total_fits <- 0L

for (x in res_list) {
  conf_mat[x$true_hyp, x$best_hyp] <- conf_mat[x$true_hyp, x$best_hyp] + 1
  surv_mat[x$true_hyp, ] <- surv_mat[x$true_hyp, ] + as.numeric(x$delta_aicc <= 4.0)
  w_mat[x$true_hyp, ] <- w_mat[x$true_hyp, ] + x$akaike_w
  total_conv <- total_conv + sum(x$convs == 0L)
  total_fits <- total_fits + length(x$convs)
}

conf_df <- data.frame(true_hyp = hyps, round(conf_mat / M_rep, 3), stringsAsFactors = FALSE)
colnames(conf_df) <- c("true_hyp", paste0("win_", hyps))
utils::write.csv(conf_df, "outputs/v1_synthetic/confusion-matrix.csv", row.names = FALSE)

surv_df <- data.frame(
  true_hyp = hyps,
  round(surv_mat / M_rep, 3),
  round(w_mat / M_rep, 3),
  stringsAsFactors = FALSE
)
colnames(surv_df) <- c("true_hyp", paste0("surv_d4_", hyps), paste0("mean_w_", hyps))
utils::write.csv(surv_df, "outputs/v1_synthetic/survival-set-matrix.csv", row.names = FALSE)

# 2. Parameter Recovery under matching true hypothesis
rec_rows <- list()
for (h in hyps) {
  sub <- Filter(function(x) x$true_hyp == h, res_list)
  th_true <- true_thetas[[h]]
  mat_hat <- do.call(rbind, lapply(sub, function(x) x$matched_theta_hat))
  conv_rate <- mean(vapply(sub, function(x) x$convs[[h]] == 0L, logical(1)))
  for (pnm in names(th_true)) {
    est <- mat_hat[, pnm]
    tv <- unname(th_true[[pnm]])
    qs <- stats::quantile(est, probs = c(0.05, 0.95), names = FALSE)
    rec_rows[[length(rec_rows) + 1L]] <- data.frame(
      hyp = h,
      param = pnm,
      true_val = round(tv, 5),
      mean_hat = round(mean(est), 5),
      median_hat = round(stats::median(est), 5),
      bias = round(mean(est) - tv, 5),
      rmse = round(sqrt(mean((est - tv)^2)), 5),
      q05 = round(qs[1], 5),
      q95 = round(qs[2], 5),
      conv_rate = round(conv_rate, 3),
      stringsAsFactors = FALSE
    )
  }
}
rec_df <- do.call(rbind, rec_rows)
utils::write.csv(rec_df, "outputs/v1_synthetic/parameter-recovery.csv", row.names = FALSE)

# 3. Temporal Holdout Predictive Calibration (2014-2022 -> 2023-2025)
cal_rows <- list()
for (h in hyps) {
  sub <- Filter(function(x) x$true_hyp == h, res_list)
  m_t <- colMeans(do.call(rbind, lapply(sub, function(x) x$cov_true)))
  m_b <- colMeans(do.call(rbind, lapply(sub, function(x) x$cov_best)))
  cal_rows[[length(cal_rows) + 1L]] <- data.frame(
    true_hyp = h,
    true_cpue_cov95 = round(m_t["cpue_cov"], 3),
    true_juv_cov95 = round(m_t["juv_cov"], 3),
    true_wha_cov95 = round(m_t["wha_cov"], 3),
    best_cpue_cov95 = round(m_b["cpue_cov"], 3),
    best_juv_cov95 = round(m_b["juv_cov"], 3),
    best_wha_cov95 = round(m_b["wha_cov"], 3),
    stringsAsFactors = FALSE
  )
}
cal_df <- do.call(rbind, cal_rows)
utils::write.csv(cal_df, "outputs/v1_synthetic/predictive-calibration.csv", row.names = FALSE)

# 4. Simulation-Calibrated GOF False-Rejection Rates & Rejection Power
# Compute both bootstrap df-adjusted rejection rate AND empirical refitted-null 95th-percentile threshold per fitted model Hj
emp_null_q95 <- numeric(length(hyps)); names(emp_null_q95) <- hyps
for (h in hyps) {
  sub_h <- Filter(function(x) x$true_hyp == h, res_list)
  devs_null <- vapply(sub_h, function(x) x$devs[[h]], numeric(1))
  emp_null_q95[[h]] <- as.numeric(stats::quantile(devs_null, probs = 0.95, names = FALSE))
}

rej_rows <- list()
for (ti in hyps) {
  sub <- Filter(function(x) x$true_hyp == ti, res_list)
  for (cj in hyps) {
    devs_ij <- vapply(sub, function(x) x$devs[[cj]], numeric(1))
    q_raw_ij <- vapply(sub, function(x) x$q95_raw[[cj]], numeric(1))
    q_adj_ij <- vapply(sub, function(x) x$q95_adj[[cj]], numeric(1))
    rej_rows[[length(rej_rows) + 1L]] <- data.frame(
      true_hyp = ti,
      fitted_hyp = cj,
      is_matched_truth = (ti == cj),
      mean_deviance = round(mean(devs_ij), 2),
      mean_boot_q95_adj = round(mean(q_adj_ij), 2),
      emp_refit_q95 = round(emp_null_q95[[cj]], 2),
      rej_rate_boot_raw = round(mean(devs_ij > q_raw_ij), 3),
      rej_rate_boot_df_adj = round(mean(devs_ij > q_adj_ij), 3),
      rej_rate_emp_null95 = round(mean(devs_ij > emp_null_q95[[cj]]), 3),
      stringsAsFactors = FALSE
    )
  }
}
rej_df <- do.call(rbind, rej_rows)
utils::write.csv(rej_df, "outputs/v1_synthetic/false-rejection-rates.csv", row.names = FALSE)

# 5. Moreno et al. (2020) Table 2 Telemetry Censoring Sensitivity (telemetry data alone)
tel_obs <- ctx$tel_df
s_base_mo <- mean(ctx$p_surv_f[49:ctx$n_fs])
g_2019_mo <- (1 - forcing$gillnet_mort_annual[forcing$year == 2019L][1L])^(1 / 12)
tel_sens_rows <- list()
for (cm in c("right_censored_km", "exits_survive", "exits_die")) {
  opt_t <- stats::optimize(function(p_exc) {
    p_w <- 1 - (1 - p_exc)^(1 / 4)
    # 12 months Nov 2018 .. Oct 2019: Jan-Apr = elements 3:6
    s_m <- rep(s_base_mo * g_2019_mo, 12L)
    s_m[3:6] <- s_m[3:6] * (1 - p_w)
    telemetry_event_time_loglik(tel_obs, s_m, censoring = cm)
  }, interval = c(0.0, 0.90), maximum = TRUE)
  p_exc_hat <- opt_t$maximum
  p_w_hat <- 1 - (1 - p_exc_hat)^(1 / 4)
  s_m_hat <- rep(s_base_mo * g_2019_mo, 12L); s_m_hat[3:6] <- s_m_hat[3:6] * (1 - p_w_hat)
  tel_sens_rows[[length(tel_sens_rows) + 1L]] <- data.frame(
    censoring_mode = cm,
    mle_excess_jan_apr = round(p_exc_hat, 4),
    implied_348d_surv = round(prod(s_m_hat)^(348 / 365), 4),
    loglik = round(opt_t$objective, 3),
    stringsAsFactors = FALSE
  )
}
tel_sens_df <- do.call(rbind, tel_sens_rows)
utils::write.csv(tel_sens_df, "outputs/v1_synthetic/telemetry-censoring-sensitivity.csv", row.names = FALSE)

cat(sprintf("\nConvergence rate: %d / %d (%.2f%%)\n", total_conv, total_fits, 100 * total_conv / total_fits))
cat("\n--- Confusion Matrix (Lowest AICc Winner Proportions) ---\n"); print(conf_df)
cat("\n--- Survival Set Matrix (Delta AICc <= 4) ---\n"); print(surv_df[, 1:8])
cat("\n--- Parameter Recovery ---\n"); print(rec_df)
cat("\n--- Temporal Holdout 95% Predictive Coverage (2014-2022 -> 2023-2025) ---\n"); print(cal_df)
cat("\n--- Matched-Truth Type I False Rejection Rates ---\n"); print(rej_df[rej_df$is_matched_truth, ])
cat("\n--- Telemetry Censoring Sensitivity (2019 Table 2 alone) ---\n"); print(tel_sens_df)
