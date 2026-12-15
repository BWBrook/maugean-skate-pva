# Phase 3C.1 Monthly Historical Reconstruction Machinery, Individual Telemetry Survival (KM & Event-Time),
# Amended Non-Circular V1 Joint Observation Likelihood, and Synthetic Hypothesis-Recovery Helpers.
# All 7 competing hypotheses (H0, HE, HJ, HA, HM, HQ, HX) run strictly on:
#   - Monthly empirical DO & temperature series (Oct 2011-Dec 2025; Nov 2004-Sep 2011 spin-up)
#   - Individual 2019 event-time telemetry histories (25 skates, Moreno et al. 2020 Table 2)
#   - Predictor-only survey effort calendar (2014, 2021-2025; zero outcome leakage)
#   - Single-use Fig. 8 spatial catch totals (163, 45, 25, 57, 102, 105) with percentage rounding tolerance

.V1_ZONES <- c("MH_TableHead", "MH_SwanBasin", "MH_WHA")
.V1_STRATA <- c("0-5m", "5-15m", ">15m")

# Load and align monthly empirical forcing grid covering Nov 2004 - Dec 2025 (254 months)
load_v1_monthly_forcing <- function(
    monthly_csv = "data/historical-forcing-monthly-2011-2025.csv",
    seasonal_csv = "data/historical-forcing-2005-2025.csv") {
  mf <- utils::read.csv(monthly_csv, stringsAsFactors = FALSE)
  sf <- utils::read.csv(seasonal_csv, stringsAsFactors = FALSE)

  # Full monthly sequence Nov 2004 .. Dec 2025 (254 months)
  dates <- seq.Date(as.Date("2004-11-01"), as.Date("2025-12-01"), by = "month")
  yr_vec <- as.integer(format(dates, "%Y"))
  mo_vec <- as.integer(format(dates, "%m"))
  n_mo <- length(dates)

  do_arr <- array(NA_real_, dim = c(n_mo, 3L, 3L), dimnames = list(NULL, .V1_ZONES, .V1_STRATA))
  se_arr <- array(0.0, dim = c(n_mo, 3L, 3L), dimnames = list(NULL, .V1_ZONES, .V1_STRATA))
  temp_arr <- array(15.0, dim = c(n_mo, 3L, 3L), dimnames = list(NULL, .V1_ZONES, .V1_STRATA))
  mhop_vec <- numeric(n_mo)
  gill_vec <- numeric(n_mo)

  # Fill Oct 2011 - Dec 2025 directly from zone x month x depth empirical aggregates
  for (z_i in seq_along(.V1_ZONES)) {
    z_nm <- .V1_ZONES[z_i]
    for (s_i in seq_along(.V1_STRATA)) {
      s_nm <- .V1_STRATA[s_i]
      sub <- mf[mf$zone == z_nm & mf$depth_stratum == s_nm, , drop = FALSE]
      idx <- match(paste(sub$year, sub$month), paste(yr_vec, mo_vec))
      keep <- !is.na(idx)
      do_arr[idx[keep], z_i, s_i] <- sub$do_pct_fused[keep]
      se_arr[idx[keep], z_i, s_i] <- sub$do_pct_conversion_se[keep]
      temp_arr[idx[keep], z_i, s_i] <- sub$temp_c_median[keep]
      if (z_i == 1L && s_i == 1L) {
        mhop_vec[idx[keep]] <- sub$mhop_injected_tpd[keep]
        gill_vec[idx[keep]] <- sub$gillnet_mort_annual[keep]
      }
    }
  }

  # Fill Nov 2004 - Sep 2011 spin-up from semi-annual empirical/proxy seasonal forcing
  for (t in seq_len(n_mo)) {
    if (!is.na(do_arr[t, 1L, 2L])) next
    y_t <- yr_vec[t]; m_t <- mo_vec[t]
    wy <- if (m_t >= 11L) y_t + 1L else y_t
    ss <- if (m_t >= 11L || m_t <= 4L) "warm" else "cool"
    sr <- sf[sf$year == wy & sf$season == ss, , drop = FALSE]
    if (!nrow(sr)) sr <- sf[1L, , drop = FALSE]
    do_arr[t, , "0-5m"] <- if (!is.na(sr$do_emp_shallow_pct[1L])) sr$do_emp_shallow_pct[1L] else 94.0
    do_arr[t, , "5-15m"] <- sr$do_regime_mid_pct[1L]
    do_arr[t, , ">15m"] <- sr$do_regime_deep_pct[1L]
    temp_arr[t, , ] <- 15.0 + sr$temp_anomaly_c[1L]
    gill_vec[t] <- sr$gillnet_mort_annual[1L]
    mhop_vec[t] <- sr$mhop_injected_tpd[1L]
  }

  # Interpolate any isolated single-cell missingness within a zone x stratum cleanly across time
  for (z_i in 1:3) {
    for (s_i in 1:3) {
      v <- do_arr[, z_i, s_i]
      if (any(is.na(v))) {
        ok <- which(!is.na(v))
        do_arr[, z_i, s_i] <- stats::approx(ok, v[ok], xout = seq_len(n_mo), rule = 2L)$y
      }
    }
  }

  list(
    dates = dates,
    year = yr_vec,
    month = mo_vec,
    n_months = n_mo,
    do_pct = do_arr,
    do_conv_se = se_arr,
    temp_c = temp_arr,
    mhop_tpd = mhop_vec,
    gillnet_mort_annual = gill_vec
  )
}

# Compare 7-month hatch survival across Aug 2022 - Feb 2023 using monthly DO vs seasonal medians
compute_cohort_monthly_vs_seasonal_hatch <- function(
    forcing,
    params,
    zone = "MH_WHA",
    stratum = "5-15m",
    start_ym = c(2022L, 8L),
    n_months = 7L,
    H_benign = 0.55) {
  idx0 <- which(forcing$year == start_ym[1L] & forcing$month == start_ym[2L])
  idx_seq <- seq.int(idx0, idx0 + n_months - 1L)
  do_mo <- forcing$do_pct[idx_seq, zone, stratum]

  # Seasonal median (Cool May-Oct 2022 vs Warm Nov 2022-Apr 2023)
  med_cool22 <- stats::median(forcing$do_pct[forcing$year == 2022L & forcing$month %in% 5:10, zone, stratum])
  med_warm23 <- stats::median(forcing$do_pct[
    (forcing$year == 2022L & forcing$month >= 11L) | (forcing$year == 2023L & forcing$month <= 4L),
    zone, stratum
  ])
  is_cool <- forcing$month[idx_seq] %in% 5:10
  do_seas <- ifelse(is_cool, med_cool22, med_warm23)

  h_step <- H_benign^(1 / n_months)
  m_mo <- do_survival_modifier(
    do_mo, half_pct = params$do_egg_half_surv_pct,
    slope = params$do_egg_logistic_slope,
    floor = params$egg_hatch_surv_hypoxic_floor,
    mode = "logistic", dt = 1 / 12, ref_duration_yr = n_months / 12
  )
  m_seas <- do_survival_modifier(
    do_seas, half_pct = params$do_egg_half_surv_pct,
    slope = params$do_egg_logistic_slope,
    floor = params$egg_hatch_surv_hypoxic_floor,
    mode = "logistic", dt = 1 / 12, ref_duration_yr = n_months / 12
  )

  list(
    do_monthly = do_mo,
    do_seasonal = do_seas,
    cum_surv_monthly = prod(h_step * m_mo),
    cum_surv_seasonal = prod(h_step * m_seas),
    rel_hatch_monthly = prod(m_mo),
    rel_hatch_seasonal = prod(m_seas)
  )
}

# Pure base-R Kaplan-Meier survival & Greenwood SE for Moreno et al. (2020) Table 2
kaplan_meier_telemetry <- function(
    tel_df = utils::read.csv("data/telemetry-2019-individuals.csv", stringsAsFactors = FALSE),
    baseline_348d_surv = 0.695^(348 / 365)) {
  t_val <- as.numeric(tel_df$followup_days)
  event <- as.integer(tel_df$fate == "dead")
  u_times <- sort(unique(t_val[event == 1L]))

  s_hat <- 1.0
  gw_sum <- 0.0
  tab_rows <- list()
  for (tj in u_times) {
    n_at_risk <- sum(t_val >= tj)
    d_j <- sum(t_val == tj & event == 1L)
    if (n_at_risk > 0L && d_j > 0L) {
      s_hat <- s_hat * (1.0 - d_j / n_at_risk)
      if (n_at_risk > d_j) {
        gw_sum <- gw_sum + d_j / (n_at_risk * (n_at_risk - d_j))
      }
      tab_rows[[length(tab_rows) + 1L]] <- data.frame(
        day = tj, n_risk = n_at_risk, n_dead = d_j,
        surv_km = s_hat, se_greenwood = s_hat * sqrt(gw_sum)
      )
    }
  }
  km_se <- s_hat * sqrt(gw_sum)
  km_tab <- do.call(rbind, tab_rows)

  n_tot <- nrow(tel_df)
  n_dead <- sum(event)
  n_surv <- sum(tel_df$fate == "survived")
  n_exit <- sum(tel_df$fate == "exited_censored")

  list(
    n_total = n_tot,
    n_dead = n_dead,
    n_survived = n_surv,
    n_exited_censored = n_exit,
    km_surv = s_hat,
    km_se = km_se,
    all_exits_survive = (n_tot - n_dead) / n_tot,
    grant_imputation_surv = (n_tot - round(0.56 * n_tot)) / n_tot,
    in_array_surv = n_surv / (n_surv + n_dead),
    implied_excess_mort_km = max(0.0, 1.0 - s_hat / baseline_348d_surv),
    curve = km_tab
  )
}

# Individual event-time survival log-likelihood across Moreno et al. (2020) Table 2 (25 skates)
# Given monthly adult survival vector s_month (e.g. Nov 2018 .. Oct 2019 = 12 months).
telemetry_event_time_loglik <- function(
    tel_df,
    s_month_2018_2019,
    censoring = c("right_censored_km", "exits_survive", "exits_die")) {
  censoring <- match.arg(censoring)
  if (length(s_month_2018_2019) < 12L) {
    stop("Need 12 monthly adult survival values spanning Nov 2018 - Oct 2019", call. = FALSE)
  }
  h_m <- -log(pmax(1e-8, pmin(1.0 - 1e-8, as.numeric(s_month_2018_2019))))
  cum_h <- c(0.0, cumsum(h_m))
  days_per_mo <- 348.0 / 12.0 # exact mapping over 348-day window (~29 d/step)

  ll <- 0.0
  for (i in seq_len(nrow(tel_df))) {
    d_i <- as.numeric(tel_df$followup_days[[i]])
    fate_i <- tel_df$fate[[i]]
    # Exact hazard exposure through min(d_i, 348)
    m_pos <- min(12.0, d_i / days_per_mo)
    k0 <- floor(m_pos)
    frac <- m_pos - k0
    h_cum <- cum_h[k0 + 1L] + if (k0 < 12L) frac * h_m[k0 + 1L] else 0.0
    m_event <- max(1L, min(12L, ceiling(m_pos)))
    h_ev <- h_m[m_event]

    if (fate_i == "dead") {
      # Survival up to interval start * probability of failing in interval of width 1/12 yr
      h_before <- cum_h[m_event]
      p_fail <- exp(-h_before) * (1.0 - exp(-h_ev))
      ll <- ll + log(max(1e-12, p_fail))
    } else if (fate_i == "survived") {
      ll <- ll - cum_h[min(13L, max(2L, ceiling(m_pos) + 1L))]
    } else {
      # exited_censored
      if (censoring == "right_censored_km") {
        ll <- ll - h_cum
      } else if (censoring == "exits_survive") {
        ll <- ll - cum_h[13L]
      } else {
        # Treat censored exit as failure event in exit month
        h_before <- cum_h[m_event]
        p_fail <- exp(-h_before) * (1.0 - exp(-h_ev))
        ll <- ll + log(max(1e-12, p_fail))
      }
    }
  }
  ll
}

.build_v1_static_context <- function(bundle, forcing) {
  sched <- build_life_schedule(bundle$rates_table, params = bundle$params, match_productivity = FALSE)
  mlt <- build_monthly_life_table(sched, incubation_months = 7L)
  n_fs <- 12L * sched$params$max_age + 1L
  idx_fs <- seq.int(8L, mlt$n_tot)

  f_tab <- mlt$rates[mlt$rates$sex == "F", ][idx_fs, ]
  m_tab <- mlt$rates[mlt$rates$sex == "M", ][idx_fs, ]
  # Remove permanent terminal death (already absorbed at max age boundary) for vectorized stepping
  p_surv_f <- f_tab$p_surv_month
  p_surv_m <- m_tab$p_surv_month
  h_mat_f <- f_tab$p_mature_hazard_month
  h_mat_m <- m_tab$p_mature_hazard_month
  tl_f <- f_tab$tl_mm_month
  tl_m <- m_tab$tl_mm_month

  sel_f <- stats::plogis(bundle$params$cpue_selectivity_slope * (tl_f - bundle$params$cpue_selectivity_l50_mm))
  sel_m <- stats::plogis(bundle$params$cpue_selectivity_slope * (tl_m - bundle$params$cpue_selectivity_l50_mm))
  is_juv_f <- tl_f < 600.0
  is_juv_m <- tl_m < 600.0

  vec_stable <- mlt$life_table$stable_age[idx_fs]
  vec_stable <- vec_stable / sum(vec_stable)

  p_disp_base <- build_gravity_dispersal(
    shares = c(
      MH_TableHead = bundle$params$init_share_tablehead,
      MH_SwanBasin = bundle$params$init_share_swanbasin,
      MH_WHA = bundle$params$init_share_wha
    ),
    mean_departure = bundle$params$disp_mh_annual,
    dt = 1 / 12,
    include_bathurst = FALSE
  )

  survey_eff <- utils::read.csv("data/historical-survey-effort.csv", stringsAsFactors = FALSE)
  tel_df <- utils::read.csv("data/telemetry-2019-individuals.csv", stringsAsFactors = FALSE)

  # Map each survey year (predictor-only!) to exact sampled calendar months:
  # 2014 & 2021: all 4 seasons (Jan, Apr, Jul, Oct representative months)
  # 2022, 2023, 2025: Autumn/Winter/Spring (Apr, Jul, Oct)
  # 2024: Aug-Oct restricted (Aug, Sep, Oct)
  samp_months <- list(
    `2014` = c(1L, 4L, 7L, 10L),
    `2021` = c(1L, 4L, 7L, 10L),
    `2022` = c(4L, 7L, 10L),
    `2023` = c(4L, 7L, 10L),
    `2024` = c(8L, 9L, 10L),
    `2025` = c(4L, 7L, 10L)
  )

  bday_idx <- which(((seq_len(n_fs) - 1L) > 0L) & (((seq_len(n_fs) - 1L) %% 12L) == 0L))
  bday_a_yr <- pmin(sched$params$max_age + 1L, ((bday_idx - 1L) %/% 12L) + 1L)
  hf_bd <- sched$female$p_mature_hazard[bday_a_yr]
  hm_bd <- sched$male$p_mature_hazard[bday_a_yr]

  f_mat_shares <- numeric(n_fs)
  m_mat_shares <- numeric(n_fs)
  for (a_yr in 0:(sched$params$max_age)) {
    idx_yr <- which((seq_len(n_fs) - 1L) %/% 12L == a_yr)
    f_mat_shares[idx_yr] <- sched$female$p_mature[a_yr + 1L]
    m_mat_shares[idx_yr] <- sched$male$p_mature[a_yr + 1L]
  }

  surv_years <- c(2014L, 2021L, 2022L, 2023L, 2024L, 2025L)
  n_mo <- forcing$n_months
  surv_yi_by_t <- integer(n_mo)
  eff_per_visit_by_t <- numeric(n_mo)
  for (yi in seq_along(surv_years)) {
    ms_list <- samp_months[[as.character(surv_years[yi])]]
    hit <- which(forcing$year == surv_years[yi] & (forcing$month %in% ms_list))
    surv_yi_by_t[hit] <- yi
    eff_per_visit_by_t[hit] <- (survey_eff$cpue_deployments[yi] * survey_eff$mean_soak_hours[yi]) / length(ms_list)
  }

  pi_base <- c(0.55, 0.25, 0.20)
  do_mid_all <- forcing$do_pct[, , "5-15m", drop = TRUE]
  do_deep_all <- forcing$do_pct[, , ">15m", drop = TRUE]

  list(
    bundle = bundle,
    schedule = sched,
    mlt = mlt,
    forcing = forcing,
    survey_eff = survey_eff,
    tel_df = tel_df,
    samp_months = samp_months,
    surv_years = surv_years,
    surv_yi_by_t = surv_yi_by_t,
    eff_per_visit_by_t = eff_per_visit_by_t,
    g_step_vec = (1 - forcing$gillnet_mort_annual)^(1 / 12),
    do_mid_all = do_mid_all,
    do_deep_all = do_deep_all,
    do_mid_vec = as.numeric(do_mid_all),
    do_deep_vec = as.numeric(do_deep_all),
    do_juv_vec = as.numeric(0.65 * do_mid_all + 0.35 * do_deep_all),
    do_score_centered = sweep(0.5 * do_mid_all + 0.5 * do_deep_all, 1L, rowMeans(0.5 * do_mid_all + 0.5 * do_deep_all), `-`),
    n_fs = n_fs,
    idx_prev = seq_len(n_fs - 1L),
    idx_next = seq.int(2L, n_fs),
    p_surv_f = p_surv_f,
    p_surv_m = p_surv_m,
    p_surv_f_mat = matrix(rep(p_surv_f, each = 3L), nrow = 3L),
    p_surv_m_mat = matrix(rep(p_surv_m, each = 3L), nrow = 3L),
    f_mat_shares = f_mat_shares,
    m_mat_shares = m_mat_shares,
    bday_idx = bday_idx,
    hf_bd_mat = matrix(rep(hf_bd, each = 3L), nrow = 3L),
    hm_bd_mat = matrix(rep(hm_bd, each = 3L), nrow = 3L),
    h_step = bundle$params$egg_hatch_surv_benign^(1 / 7),
    tau_wts = mlt$life_table$stable_age[1:7] / sum(mlt$life_table$stable_age[8:mlt$n_tot]),
    h_mat_f = h_mat_f,
    h_mat_m = h_mat_m,
    sel_f = sel_f,
    sel_m = sel_m,
    sel_f_juv = sel_f * is_juv_f,
    sel_m_juv = sel_m * is_juv_m,
    is_juv_f = is_juv_f,
    is_juv_m = is_juv_m,
    vec_stable = vec_stable,
    p_disp_base = p_disp_base,
    p_disp_base_t = t(p_disp_base),
    gamma_month = 1 - (1 - (bundle$params$disp_mh_annual / (1 - sum(pi_base^2))))^(1 / 12),
    pi_base = pi_base,
    is_bday = ((seq_len(n_fs) - 1L) > 0L) & (((seq_len(n_fs) - 1L) %% 12L) == 0L)
  )
}

.get_default_hyp_theta <- function(hyp) {
  switch(
    hyp,
    H0 = c(log_n2005 = log(1500), log_q0 = log(0.00018)),
    HE = c(log_n2005 = log(1500), log_q0 = log(0.00018), do_egg_half = 32.0),
    HJ = c(log_n2005 = log(1500), log_q0 = log(0.00018), do_juv_half = 30.0),
    HA = c(log_n2005 = log(1500), log_q0 = log(0.00018), logit_cat2019 = stats::qlogis(0.38)),
    HM = c(log_n2005 = log(1500), log_q0 = log(0.00018), beta_move = 0.08),
    HQ = c(log_n2005 = log(1500), log_q0 = log(0.00018), beta_q_do = 0.50, beta_q_spring = 0.20),
    HX = c(log_n2005 = log(1500), log_q0 = log(0.00018), do_egg_half = 32.0, logit_cat2019 = stats::qlogis(0.38), beta_q_spring = 0.20)
  )
}

.get_hyp_bounds <- function(hyp) {
  lo <- c(log_n2005 = log(200), log_q0 = log(1e-6))
  hi <- c(log_n2005 = log(15000), log_q0 = log(0.02))
  if (hyp %in% c("HE", "HX")) {
    lo <- c(lo, do_egg_half = 12.0); hi <- c(hi, do_egg_half = 55.0)
  }
  if (hyp == "HJ") {
    lo <- c(lo, do_juv_half = 10.0); hi <- c(hi, do_juv_half = 52.0)
  }
  if (hyp %in% c("HA", "HX")) {
    lo <- c(lo, logit_cat2019 = stats::qlogis(0.02)); hi <- c(hi, logit_cat2019 = stats::qlogis(0.85))
  }
  if (hyp == "HM") {
    lo <- c(lo, beta_move = -0.20); hi <- c(hi, beta_move = 0.30)
  }
  if (hyp == "HQ") {
    lo <- c(lo, beta_q_do = -1.50, beta_q_spring = -1.50)
    hi <- c(hi, beta_q_do = 2.00, beta_q_spring = 2.00)
  }
  if (hyp == "HX") {
    lo <- c(lo, beta_q_spring = -1.50); hi <- c(hi, beta_q_spring = 2.00)
  }
  list(lower = lo, upper = hi)
}

# Fast deterministic monthly trajectory aligned identically to OpenPVA seasonal biology
simulate_v1_monthly_trajectory <- function(
    ctx,
    hyp = c("H0", "HE", "HJ", "HA", "HM", "HQ", "HX"),
    theta = .get_default_hyp_theta(hyp)) {
  hyp <- match.arg(hyp)
  p <- ctx$bundle$params
  frc <- ctx$forcing
  n_mo <- frc$n_months
  n_fs <- ctx$n_fs
  n0 <- exp(unname(theta[["log_n2005"]]))
  q0 <- exp(unname(theta[["log_q0"]]))

  # Resolve active mechanistic parameters per hypothesis
  egg_half <- if ("do_egg_half" %in% names(theta)) unname(theta[["do_egg_half"]]) else 0.0
  juv_half <- if ("do_juv_half" %in% names(theta)) unname(theta[["do_juv_half"]]) else 0.0
  cat2019 <- if ("logit_cat2019" %in% names(theta)) stats::plogis(unname(theta[["logit_cat2019"]])) else 0.05
  beta_mv <- if ("beta_move" %in% names(theta)) unname(theta[["beta_move"]]) else 0.0
  beta_qd <- if ("beta_q_do" %in% names(theta)) unname(theta[["beta_q_do"]]) else 0.0
  beta_qs <- if ("beta_q_spring" %in% names(theta)) unname(theta[["beta_q_spring"]]) else 0.0

  # Initialize age-sex-zone arrays (F, M separated into immature & mature)
  init_tot <- n0 * ctx$vec_stable
  f_tot0 <- 0.5 * outer(ctx$pi_base, init_tot)
  m_tot0 <- 0.5 * outer(ctx$pi_base, init_tot)
  f_imm <- f_tot0 * rep(1 - ctx$f_mat_shares, each = 3L)
  f_mat <- f_tot0 * rep(ctx$f_mat_shares, each = 3L)
  m_imm <- m_tot0 * rep(1 - ctx$m_mat_shares, each = 3L)
  m_mat <- m_tot0 * rep(ctx$m_mat_shares, each = 3L)

  # Initialize steady-state incubating capsules matching stable age
  tau_wts <- ctx$tau_wts * n0
  eggs_base <- outer(ctx$pi_base, tau_wts)
  eggs_shal <- (1 - p$egg_depth_deep_share) * eggs_base
  eggs_deep <- p$egg_depth_deep_share * eggs_base
  h_step <- ctx$h_step

  use_egg_do <- hyp %in% c("HE", "HX")
  use_juv_do <- hyp %in% c("HJ")
  use_ad_cat <- hyp %in% c("HA", "HX")

  # Vectorized precomputation of DO survival modifier matrices (n_mo x 3)
  if (use_egg_do) {
    m_e_shal_mat <- matrix(do_survival_modifier(
      ctx$do_mid_vec, egg_half, p$do_egg_logistic_slope,
      floor = 0.05, mode = "logistic", dt = 1 / 12, ref_duration_yr = 7 / 12
    ), nrow = n_mo, ncol = 3L)
    m_e_deep_mat <- matrix(do_survival_modifier(
      ctx$do_deep_vec, egg_half, p$do_egg_logistic_slope,
      floor = 0.05, mode = "logistic", dt = 1 / 12, ref_duration_yr = 7 / 12
    ), nrow = n_mo, ncol = 3L)
  } else {
    m_e_shal_mat <- matrix(1.0, nrow = n_mo, ncol = 3L)
    m_e_deep_mat <- matrix(1.0, nrow = n_mo, ncol = 3L)
  }
  if (use_juv_do) {
    m_juv_mat <- matrix(do_survival_modifier(
      ctx$do_juv_vec, juv_half, p$do_adult_logistic_slope,
      floor = 0.15, mode = "logistic", dt = 1 / 12, ref_duration_yr = 1.0
    ), nrow = n_mo, ncol = 3L)
  } else {
    m_juv_mat <- matrix(1.0, nrow = n_mo, ncol = 3L)
  }

  # Accumulators for observations
  surv_years <- ctx$surv_years
  ny <- length(surv_years)
  catch_zone_yr <- matrix(0, nrow = ny, ncol = 3L)
  catch_juv_yr <- numeric(ny)
  catch_tot_yr <- numeric(ny)
  catch_fem_yr <- numeric(ny)
  catch_male_yr <- numeric(ny)
  n_2014_vals <- numeric()
  ad_surv_tel <- numeric(12L)
  stays_21_25 <- numeric()

  bday_idx <- ctx$bday_idx
  hf_bd_mat <- ctx$hf_bd_mat
  hm_bd_mat <- ctx$hm_bd_mat
  idx_prev <- ctx$idx_prev
  idx_next <- ctx$idx_next
  p_disp_base <- ctx$p_disp_base
  p_disp_base_t <- ctx$p_disp_base_t
  g_step_vec <- ctx$g_step_vec
  yr_vec <- frc$year
  mo_vec <- frc$month
  surv_yi_by_t <- ctx$surv_yi_by_t
  eff_per_visit_by_t <- ctx$eff_per_visit_by_t
  do_mid_all <- ctx$do_mid_all
  do_deep_all <- ctx$do_deep_all
  do_sc_cent <- ctx$do_score_centered
  # 2019 Jan-Apr excess rate applied across 4 warm months when HA/HX active
  p_warm_mo_2019 <- 1 - (1 - cat2019)^(1 / 4)

  juv_mask_cols <- 1:48
  ad_mask_cols <- 49:n_fs
  p_surv_f_mat_0 <- ctx$p_surv_f_mat
  p_surv_m_mat_0 <- ctx$p_surv_m_mat
  p_surv_f_ad <- ctx$p_surv_f[ad_mask_cols]
  p_surv_m_ad <- ctx$p_surv_m[ad_mask_cols]
  diag_disp_base <- diag(p_disp_base)
  b_ovip <- p$breeding_prob_baseline * p$wild_eggs_per_mature_female
  egg_deep_sh <- p$egg_depth_deep_share

  for (t in seq_len(n_mo)) {
    yr_t <- yr_vec[t]; mo_t <- mo_vec[t]
    g_step <- g_step_vec[t]
    m_e_shal <- m_e_shal_mat[t, ]
    m_e_deep <- m_e_deep_mat[t, ]
    m_juv_z <- m_juv_mat[t, ]

    if (use_ad_cat && yr_t == 2019L && mo_t <= 4L) {
      m_ad_z <- rep(1 - p_warm_mo_2019, 3L)
    } else {
      m_ad_z <- c(1, 1, 1)
    }

    # Record Nov 2018 - Oct 2019 weighted sex-specific adult monthly survival for telemetry likelihood
    if ((yr_t == 2018L && mo_t >= 11L) || (yr_t == 2019L && mo_t <= 10L)) {
      tel_idx <- if (yr_t == 2018L) mo_t - 10L else mo_t + 2L
      ad_shares_z <- rowSums(f_mat[, ad_mask_cols, drop = FALSE] + m_mat[, ad_mask_cols, drop = FALSE])
      tot_ad <- sum(ad_shares_z)
      ad_shares_z <- if (tot_ad > 0) ad_shares_z / tot_ad else ctx$pi_base
      s_base_ad <- if (tot_ad > 0) {
        (sum(f_mat[, ad_mask_cols, drop = FALSE] %*% p_surv_f_ad) +
           sum(m_mat[, ad_mask_cols, drop = FALSE] %*% p_surv_m_ad)) / tot_ad
      } else {
        0.5 * (mean(p_surv_f_ad) + mean(p_surv_m_ad))
      }
      ad_surv_tel[tel_idx] <- sum(ad_shares_z * m_ad_z) * g_step * s_base_ad
    }

    # 1. Free-swimming survival (vectorized across zones x age-months)
    sf_mat <- p_surv_f_mat_0 * g_step
    sm_mat <- p_surv_m_mat_0 * g_step
    sf_mat[, juv_mask_cols] <- sf_mat[, juv_mask_cols] * m_juv_z
    sm_mat[, juv_mask_cols] <- sm_mat[, juv_mask_cols] * m_juv_z
    sf_mat[, ad_mask_cols] <- sf_mat[, ad_mask_cols] * m_ad_z
    sm_mat[, ad_mask_cols] <- sm_mat[, ad_mask_cols] * m_ad_z
    f_imm <- f_imm * sf_mat
    f_mat <- f_mat * sf_mat
    m_imm <- m_imm * sm_mat
    m_mat <- m_mat * sm_mat

    # 2. Horizontal dispersal (base stationary OR HM DO-avoidance tilt)
    if (hyp == "HM") {
      pi_t <- ctx$pi_base * exp(beta_mv * do_sc_cent[t, ])
      pi_t <- pi_t / sum(pi_t)
      p_d <- (1 - ctx$gamma_month) * diag(3L) + ctx$gamma_month * matrix(rep(pi_t, each = 3L), nrow = 3L)
      p_dt <- t(p_d)
      diag_d <- diag(p_d)
    } else {
      p_dt <- p_disp_base_t
      diag_d <- diag_disp_base
    }
    f_imm <- p_dt %*% f_imm
    f_mat <- p_dt %*% f_mat
    m_imm <- p_dt %*% m_imm
    m_mat <- p_dt %*% m_mat

    if (yr_t >= 2021L && yr_t <= 2025L) {
      z_pop <- rowSums(f_mat + m_mat)
      stays_21_25 <- c(stays_21_25, sum((z_pop / max(1e-9, sum(z_pop))) * diag_d))
    }

    # 3. Age shift + maturation on birthday months
    f_imm[, idx_next] <- f_imm[, idx_prev]; f_imm[, 1L] <- 0.0
    f_mat[, idx_next] <- f_mat[, idx_prev]; f_mat[, 1L] <- 0.0
    m_imm[, idx_next] <- m_imm[, idx_prev]; m_imm[, 1L] <- 0.0
    m_mat[, idx_next] <- m_mat[, idx_prev]; m_mat[, 1L] <- 0.0

    new_mf <- f_imm[, bday_idx] * hf_bd_mat
    f_imm[, bday_idx] <- f_imm[, bday_idx] - new_mf
    f_mat[, bday_idx] <- f_mat[, bday_idx] + new_mf

    new_mm <- m_imm[, bday_idx] * hm_bd_mat
    m_imm[, bday_idx] <- m_imm[, bday_idx] - new_mm
    m_mat[, bday_idx] <- m_mat[, bday_idx] + new_mm

    # 4. Capsule survival + hatch at month 7
    eggs_shal <- eggs_shal * (h_step * m_e_shal)
    eggs_deep <- eggs_deep * (h_step * m_e_deep)
    hatched_z <- eggs_shal[, 7L] + eggs_deep[, 7L]
    f_imm[, 1L] <- f_imm[, 1L] + p$offspring_female_prob * hatched_z
    m_imm[, 1L] <- m_imm[, 1L] + (1 - p$offspring_female_prob) * hatched_z

    eggs_shal[, 2:7] <- eggs_shal[, 1:6]
    eggs_deep[, 2:7] <- eggs_deep[, 1:6]

    # 5. Birthday oviposition (eligible females on age_mo %% 12 == 0 & age_mo > 0)
    laid_z <- rowSums(f_mat[, bday_idx]) * b_ovip
    eggs_shal[, 1L] <- (1 - egg_deep_sh) * laid_z
    eggs_deep[, 1L] <- egg_deep_sh * laid_z

    # 6. Survey & benchmark recording
    yi <- surv_yi_by_t[t]
    if (yi > 0L) {
      if (yi == 1L) {
        n_2014_vals <- c(n_2014_vals, sum(f_imm + f_mat + m_imm + m_mat))
      }
      if (hyp %in% c("HQ", "HX")) {
        # Austral spring: Sep-Nov (mo_t %in% 9:11)
        is_spr <- if (mo_t %in% 9:11) 1.0 else 0.0
        do_av <- 0.5 * do_mid_all[t, ] + 0.5 * do_deep_all[t, ]
        q_z <- q0 * exp(beta_qd * ((45.0 - do_av) / 20.0) + beta_qs * is_spr)
      } else {
        q_z <- rep(q0, 3L)
      }
      eff_per_visit <- eff_per_visit_by_t[t]
      f_tot <- f_imm + f_mat; m_tot <- m_imm + m_mat
      exp_f_z <- as.numeric(f_tot %*% ctx$sel_f) * q_z * eff_per_visit
      exp_m_z <- as.numeric(m_tot %*% ctx$sel_m) * q_z * eff_per_visit
      exp_juv <- sum((as.numeric(f_tot %*% ctx$sel_f_juv) + as.numeric(m_tot %*% ctx$sel_m_juv)) * q_z) * eff_per_visit

      catch_zone_yr[yi, ] <- catch_zone_yr[yi, ] + exp_f_z + exp_m_z
      catch_tot_yr[yi] <- catch_tot_yr[yi] + sum(exp_f_z + exp_m_z)
      catch_juv_yr[yi] <- catch_juv_yr[yi] + exp_juv
      catch_fem_yr[yi] <- catch_fem_yr[yi] + sum(exp_f_z)
      catch_male_yr[yi] <- catch_male_yr[yi] + sum(exp_m_z)
    }
  }

  # Same-site recapture expectation over average ~1.4 yr inter-recapture interval
  stay_1yr_mean <- if (length(stays_21_25)) mean(stays_21_25)^12 else 0.90
  row_sums_sp <- pmax(1e-9, rowSums(catch_zone_yr))
  spatial_shares <- sweep(catch_zone_yr, 1L, row_sums_sp, `/`)
  colnames(spatial_shares) <- .V1_ZONES

  list(
    hyp = hyp,
    theta = theta,
    years = surv_years,
    pred_cpue_catches = catch_tot_yr,
    pred_cpue_rate = catch_tot_yr / (ctx$survey_eff$cpue_deployments * ctx$survey_eff$mean_soak_hours),
    pred_juv_share = catch_juv_yr / pmax(1e-9, catch_tot_yr),
    pred_spatial_shares = spatial_shares,
    pred_wha_share = spatial_shares[, "MH_WHA"],
    pred_th_share = spatial_shares[, "MH_TableHead"],
    pred_n_2014 = mean(n_2014_vals),
    ad_surv_2018_2019 = ad_surv_tel,
    pred_same_site_recap_prob = stay_1yr_mean,
    pred_female_share = sum(catch_fem_yr) / max(1e-9, sum(catch_fem_yr + catch_male_yr))
  )
}

# Amended non-circular V1 joint observation log-likelihood:
# - Uses NB/overdispersed catch counts with predictor effort (no shared 2014 denominator distortion)
# - Binomial length-sample juv <600 mm counts
# - Figure 8 spatial multinomial counts (163, 45, 25, 57, 102, 105), 2014 spatial split counted ONCE
# - Moreno (2020) Table 2 individual event-time likelihood (zero prior/likelihood double-use)
# - Bell et al. (2016) 2014 Chao Mth N0 log-normal anchor
# - Optional full-sample-only same-site recapture (10/10) & sex ratio (389/791), excluded from split-CV folds
v1_joint_loglik <- function(
    sim_out,
    obs_data,
    ctx,
    eval_years_idx = seq_len(6L),
    include_telemetry = TRUE,
    include_full_sample_aux = TRUE,
    censoring_mode = "right_censored_km",
    nb_disp_k = 6.0) {
  ll <- 0.0

  # 1. Catch counts via Negative Binomial log-likelihood (absorbs seasonal-variability variance)
  y_c <- as.numeric(obs_data$cpue_catches[eval_years_idx])
  mu_c <- pmax(1e-6, sim_out$pred_cpue_catches[eval_years_idx])
  ll_cpue <- sum(stats::dnbinom(round(y_c), size = nb_disp_k, mu = mu_c, log = TRUE))
  ll <- ll + ll_cpue

  # 2. Binomial juvenile <600 mm counts on exact length_sample_n
  n_len <- as.integer(obs_data$length_sample_n[eval_years_idx])
  k_juv <- as.integer(obs_data$juveniles_lt600mm_n[eval_years_idx])
  p_juv <- pmin(1 - 1e-6, pmax(1e-6, sim_out$pred_juv_share[eval_years_idx]))
  ll_juv <- sum(stats::dbinom(k_juv, size = n_len, prob = p_juv, log = TRUE))
  ll <- ll + ll_juv

  # 3. Spatial catch composition across WHA / TH / SB using Figure 8 spatial totals
  #    Includes 2014 spatial split EXACTLY ONCE; accounts for +/-0.5% integer percentage rounding via pseudo-Dirichlet-Multinomial inflation (phi=0.85)
  n_sp <- as.integer(obs_data$spatial_catch_total[eval_years_idx])
  p_sp <- sim_out$pred_spatial_shares[eval_years_idx, , drop = FALSE]
  p_sp[] <- pmax(1e-5, p_sp)
  p_sp <- p_sp / rowSums(p_sp)
  k_wha <- pmin(n_sp, pmax(0L, as.integer(round(obs_data$wha_raw_catch_share[eval_years_idx] * n_sp))))
  k_th <- pmin(n_sp - k_wha, pmax(0L, as.integer(round(obs_data$th_raw_catch_share[eval_years_idx] * n_sp))))
  k_sb <- pmax(0L, n_sp - k_wha - k_th)
  ll_spatial <- 0.85 * sum(
    lfactorial(n_sp) - lfactorial(k_wha) - lfactorial(k_th) - lfactorial(k_sb) +
      k_wha * log(p_sp[, "MH_WHA"]) + k_th * log(p_sp[, "MH_TableHead"]) + k_sb * log(p_sp[, "MH_SwanBasin"])
  )
  ll <- ll + ll_spatial

  # 4. 2014 Chao Mth N0 log-normal anchor (if 2014 in eval_years_idx)
  ll_chao <- 0.0
  if (1L %in% eval_years_idx) {
    sd_log_n0 <- (log(6247) - log(1827)) / (2 * 1.96)
    ll_chao <- stats::dnorm(log(max(1, sim_out$pred_n_2014)), mean = log(obs_data$chao_n_2014 %||% 3177), sd = sd_log_n0, log = TRUE)
    ll <- ll + ll_chao
  }

  # 5. Individual event-time 2019 telemetry likelihood (controlled explicitly so holdout folds never leak 2019 telemetry)
  ll_tel <- 0.0
  if (isTRUE(include_telemetry)) {
    tel_use <- obs_data$tel_df %||% ctx$tel_df
    ll_tel <- telemetry_event_time_loglik(tel_use, sim_out$ad_surv_2018_2019, censoring = censoring_mode)
    ll <- ll + ll_tel
  }

  # 6. Full-sample-only auxiliary checks (same-site 10/10 recaptures), excluded from split CV!
  ll_aux_full <- 0.0
  if (isTRUE(include_full_sample_aux)) {
    p_stay <- pmin(1 - 1e-6, pmax(1e-6, sim_out$pred_same_site_recap_prob))
    k_stay <- obs_data$recap_same_site_k %||% 10L
    n_recap <- obs_data$recap_total_n %||% 10L
    ll_aux_full <- stats::dbinom(k_stay, size = n_recap, prob = p_stay, log = TRUE)
    ll <- ll + ll_aux_full
  }

  list(
    total_loglik = ll,
    components = c(cpue = ll_cpue, juv = ll_juv, spatial = ll_spatial, chao = ll_chao, tel = ll_tel, aux_full = ll_aux_full)
  )
}

# Composite GOF discrepancy deviance for simulation-calibrated rejection testing
v1_gof_deviance <- function(
    sim_out,
    obs_data,
    ctx,
    eval_years_idx = seq_len(6L),
    include_telemetry = TRUE,
    nb_disp_k = 6.0) {
  y_c <- pmax(0, round(as.numeric(obs_data$cpue_catches[eval_years_idx])))
  mu_c <- pmax(1e-6, sim_out$pred_cpue_catches[eval_years_idx])
  dev_cpue <- 2.0 * sum(
    ifelse(y_c > 0, y_c * log(y_c / mu_c), 0.0) -
      (y_c + nb_disp_k) * log((y_c + nb_disp_k) / (mu_c + nb_disp_k))
  )

  n_len <- pmax(1L, as.integer(obs_data$length_sample_n[eval_years_idx]))
  k_juv <- pmin(n_len, pmax(0L, as.integer(obs_data$juveniles_lt600mm_n[eval_years_idx])))
  p_juv <- pmin(1 - 1e-6, pmax(1e-6, sim_out$pred_juv_share[eval_years_idx]))
  dev_juv <- 2.0 * sum(
    ifelse(k_juv > 0L, k_juv * log(k_juv / (n_len * p_juv)), 0.0) +
      ifelse(n_len - k_juv > 0L, (n_len - k_juv) * log((n_len - k_juv) / (n_len * (1.0 - p_juv))), 0.0)
  )

  n_sp <- pmax(1L, as.integer(obs_data$spatial_catch_total[eval_years_idx]))
  p_sp <- sim_out$pred_spatial_shares[eval_years_idx, , drop = FALSE]
  p_sp[] <- pmax(1e-5, p_sp)
  p_sp <- p_sp / rowSums(p_sp)
  k_wha <- pmin(n_sp, pmax(0L, as.integer(round(obs_data$wha_raw_catch_share[eval_years_idx] * n_sp))))
  k_th <- pmin(n_sp - k_wha, pmax(0L, as.integer(round(obs_data$th_raw_catch_share[eval_years_idx] * n_sp))))
  k_sb <- pmax(0L, n_sp - k_wha - k_th)
  dev_spatial <- 0.85 * 2.0 * sum(
    ifelse(k_wha > 0L, k_wha * log(k_wha / (n_sp * p_sp[, "MH_WHA"])), 0.0) +
      ifelse(k_th > 0L, k_th * log(k_th / (n_sp * p_sp[, "MH_TableHead"])), 0.0) +
      ifelse(k_sb > 0L, k_sb * log(k_sb / (n_sp * p_sp[, "MH_SwanBasin"])), 0.0)
  )

  dev_chao <- 0.0
  if (1L %in% eval_years_idx) {
    sd_log_n0 <- (log(6247) - log(1827)) / (2 * 1.96)
    dev_chao <- ((log(max(1, sim_out$pred_n_2014)) - log(obs_data$chao_n_2014 %||% 3177)) / sd_log_n0)^2
  }

  dev_tel <- 0.0
  if (isTRUE(include_telemetry)) {
    tel_use <- obs_data$tel_df %||% ctx$tel_df
    km_obs <- kaplan_meier_telemetry(tel_use)
    p_tel_pred <- prod(pmin(1 - 1e-6, pmax(1e-6, sim_out$ad_surv_2018_2019)))^(348.0 / 365.0)
    dev_tel <- ((km_obs$km_surv - p_tel_pred) / max(0.03, km_obs$km_se))^2
  }

  total_dev <- dev_cpue + dev_juv + dev_spatial + dev_chao + dev_tel
  list(
    total_deviance = total_dev,
    components = c(cpue = dev_cpue, juv = dev_juv, spatial = dev_spatial, chao = dev_chao, tel = dev_tel)
  )
}

# Simulate synthetic observation dataset from a true hypothesis trajectory (never touching real catches)
simulate_synthetic_v1_dataset <- function(ctx, true_hyp, true_theta, nb_disp_k = 6.0, seed = 1L) {
  set.seed(as.integer(seed))
  sim_true <- simulate_v1_monthly_trajectory(ctx, hyp = true_hyp, theta = true_theta)

  cpue_catches <- stats::rnbinom(6L, size = nb_disp_k, mu = pmax(0.5, sim_true$pred_cpue_catches))
  # Use exact Woolley et al. (2026) survey denominators (without reading empirical catches/shares!)
  n_len <- c(161L, 44L, 24L, 50L, 99L, 104L)
  k_juv <- stats::rbinom(6L, size = n_len, prob = pmin(0.99, pmax(0.01, sim_true$pred_juv_share)))

  sp_tot <- c(163L, 45L, 25L, 57L, 102L, 105L)
  p_sp <- sim_true$pred_spatial_shares
  sp_draws <- t(vapply(1:6, function(i) as.integer(stats::rmultinom(1L, size = sp_tot[i], prob = p_sp[i, ])), integer(3L)))
  colnames(sp_draws) <- .V1_ZONES
  # Apply 1-percentage-point rounding just like Woolley Fig. 8!
  wha_share <- round(sp_draws[, "MH_WHA"] / pmax(1L, sp_tot), 2)
  th_share <- round(sp_draws[, "MH_TableHead"] / pmax(1L, sp_tot), 2)

  # Synthetic 2014 Chao Mth estimate
  sd_log_n0 <- (log(6247) - log(1827)) / (2 * 1.96)
  chao_n <- exp(stats::rnorm(1L, mean = log(max(100, sim_true$pred_n_2014)), sd = sd_log_n0))

  # Synthetic 25-skate telemetry dataset matching exact Table 2 max follow-up windows (348 d vs 344 d)
  tel_base <- ctx$tel_df
  h_ad <- -log(pmax(1e-6, pmin(1 - 1e-6, sim_true$ad_surv_2018_2019)))
  h_cens_mo <- -log(1 - 7 / 25) / 12.0 # baseline array exit hazard (~7 exits across 25 skates)
  syn_days <- integer(nrow(tel_base))
  syn_fate <- character(nrow(tel_base))
  days_max_i <- ifelse(tel_base$release_date >= "2018-11-17", 344L, 348L)
  for (i in seq_len(nrow(tel_base))) {
    alive <- TRUE
    for (mo_k in 1:12) {
      t_dead <- stats::rexp(1L, rate = max(1e-6, h_ad[mo_k]))
      t_cens <- stats::rexp(1L, rate = h_cens_mo)
      if (min(t_dead, t_cens) < 1.0) {
        d_done <- min(days_max_i[i], max(1L, as.integer(round(((mo_k - 1L) + min(t_dead, t_cens)) * (348 / 12)))))
        syn_days[i] <- d_done
        syn_fate[i] <- if (t_dead <= t_cens) "dead" else "exited_censored"
        alive <- FALSE
        break
      }
    }
    if (alive) {
      syn_days[i] <- days_max_i[i]
      syn_fate[i] <- "survived"
    }
  }
  tel_syn <- tel_base
  tel_syn$followup_days <- syn_days
  tel_syn$fate <- syn_fate

  # Synthetic 10 recaptures
  k_stay <- stats::rbinom(1L, size = 10L, prob = pmin(0.999, pmax(0.05, sim_true$pred_same_site_recap_prob)))

  list(
    true_hyp = true_hyp,
    true_theta = true_theta,
    sim_true = sim_true,
    cpue_catches = cpue_catches,
    length_sample_n = n_len,
    juveniles_lt600mm_n = k_juv,
    spatial_catch_total = sp_tot,
    wha_raw_catch_share = wha_share,
    th_raw_catch_share = th_share,
    chao_n_2014 = chao_n,
    tel_df = tel_syn,
    recap_same_site_k = k_stay,
    recap_total_n = 10L
  )
}

fit_v1_hypothesis <- function(
    ctx,
    obs_data,
    hyp,
    eval_years_idx = seq_len(6L),
    include_telemetry = TRUE,
    include_full_sample_aux = TRUE,
    nb_disp_k = 6.0) {
  bnds <- .get_hyp_bounds(hyp)
  par0 <- .get_default_hyp_theta(hyp)
  par0 <- pmin(bnds$upper - 1e-4, pmax(bnds$lower + 1e-4, par0))

  obj <- function(par) {
    names(par) <- names(par0)
    sim <- simulate_v1_monthly_trajectory(ctx, hyp = hyp, theta = par)
    res <- v1_joint_loglik(
      sim, obs_data, ctx,
      eval_years_idx = eval_years_idx,
      include_telemetry = include_telemetry,
      include_full_sample_aux = include_full_sample_aux,
      nb_disp_k = nb_disp_k
    )
    -res$total_loglik
  }

  opt <- stats::nlminb(
    start = par0,
    objective = obj,
    lower = bnds$lower,
    upper = bnds$upper,
    control = list(eval.max = 150L, iter.max = 75L, rel.tol = 1e-5)
  )
  theta_hat <- opt$par; names(theta_hat) <- names(par0)
  sim_hat <- simulate_v1_monthly_trajectory(ctx, hyp = hyp, theta = theta_hat)
  ll_hat <- v1_joint_loglik(
    sim_hat, obs_data, ctx,
    eval_years_idx = eval_years_idx,
    include_telemetry = include_telemetry,
    include_full_sample_aux = include_full_sample_aux,
    nb_disp_k = nb_disp_k
  )
  k_p <- length(theta_hat)
  # Effective observation count across included data blocks
  n_eff <- 3L * length(eval_years_idx) +
    (if (1L %in% eval_years_idx) 1L else 0L) +
    (if (isTRUE(include_telemetry)) 1L else 0L) +
    (if (isTRUE(include_full_sample_aux)) 1L else 0L)
  aicc <- 2 * (-ll_hat$total_loglik) + 2 * k_p + (2 * k_p * (k_p + 1)) / max(1, n_eff - k_p - 1)

  list(
    hyp = hyp,
    theta_hat = theta_hat,
    loglik = ll_hat$total_loglik,
    components = ll_hat$components,
    aicc = aicc,
    k_par = k_p,
    convergence = opt$convergence,
    sim_hat = sim_hat
  )
}
