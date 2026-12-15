# Monthly V1 dynamics and forcing. Survey outcomes are never read here.
# Empirical monthly forcing from October 2011 and coarser spin-up from November 2004.
# Survey effort is read separately. The observation and telemetry modules consume outcomes.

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
      expected <- which(dates >= as.Date("2011-10-01"))
      if (anyDuplicated(idx) || !identical(sort(idx), expected)) stop("Unbalanced DO panel")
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
    if (nrow(sr) != 1L) stop('Missing or duplicated warm/cool forcing row')
    do_arr[t, , "0-5m"] <- if (!is.na(sr$do_emp_shallow_pct[1L])) sr$do_emp_shallow_pct[1L] else 94.0
    do_arr[t, , "5-15m"] <- sr$do_regime_mid_pct[1L]
    do_arr[t, , ">15m"] <- sr$do_regime_deep_pct[1L]
    temp_arr[t, , ] <- 15.0 + sr$temp_anomaly_c[1L]
    gill_vec[t] <- sr$gillnet_mort_annual[1L]
    mhop_vec[t] <- sr$mhop_injected_tpd[1L]
  }

  # Missing input cells must be resolved and labelled at ingestion.
  if (any(!is.finite(do_arr)) || any(!is.finite(temp_arr))) stop("Incomplete forcing")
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
    H_benign = params$egg_hatch_surv_benign) {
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


.V1_HYPOTHESES <- c("H0", "HE", "HJ", "HA", "HM", "HQ", "HX")
.V1_YEARS <- c(2014L, 2021:2025)
.V1_TRAIN <- 1:3
.V1_TEST <- 4:6

# Keep survey design separate from outcomes, including the published peak season.
.build_v1_static_context <- function(bundle, forcing, effort_path = "data/historical-survey-effort.csv",
                                     maturity_col = "p_mature", longevity_mode = "cap_only",
                                     effort = NULL, acute_tl = NULL, gill_tl = NULL) {
  p <- bundle$params
  eff <- effort %||% utils::read.csv(effort_path, stringsAsFactors = FALSE)
  if (!identical(eff$year, .V1_YEARS) ||
      any(grepl("catch|peak|share|juvenile|length_sample|^notes$", names(eff)))) {
    stop("Expected the six survey designs in time order, without outcomes")
  }
  sch <- build_life_schedule(bundle$rates_table, params = p, maturity_col = maturity_col,
                             longevity_mode = longevity_mode)
  tau <- as.integer(p$egg_incubation_months)
  if (p$egg_incubation_months != tau || tau < 2L) stop("V1 requires whole-month incubation >= 2")
  mlt <- build_monthly_life_table(sch, incubation_months = tau)
  fs <- (tau + 1L):mlt$n_tot
  ages <- seq_along(fs) - 1L
  rates <- mlt$rates[mlt$rates$is_egg == 0L, ]
  n <- length(ages)
  pi <- setNames(c(p$init_share_tablehead, p$init_share_swanbasin, p$init_share_wha), .V1_ZONES)
  pd <- build_gravity_dispersal(pi, p$disp_mh_annual, dt = 1 / 12, include_bathurst = FALSE)
  gamma <- pd[1, 2] / pi[2]
  stable <- mlt$life_table$stable_age / sum(mlt$life_table$stable_age[fs])
  init <- outer(pi, c(stable[fs] * p$offspring_female_prob, stable[fs] * (1 - p$offspring_female_prob)))
  mature <- c(sch$female$p_mature[ages %/% 12L + 1L], sch$male$p_mature[ages %/% 12L + 1L])
  months <- strsplit(eff$survey_months_proxy, ";", fixed = TRUE)
  t_visit <- lapply(seq_along(months), function(i) {
    mm <- as.integer(months[[i]])
    stopifnot(all(mm %in% 1:12), !anyDuplicated(mm))
    which(forcing$year == eff$year[i] & forcing$month %in% mm)
  })
  if (any(lengths(months) != lengths(t_visit))) stop("Survey outside forcing calendar")
  at <- unlist(t_visit)
  yi <- rep(seq_along(t_visit), lengths(t_visit))
  mid <- forcing$do_pct[, , "5-15m"]
  deep <- forcing$do_pct[, , ">15m"]
  av <- (mid + deep) / 2
  # The survey matrix has one row per visit and zone, with TH/SB/WHA contiguous.
  visit <- data.frame(index = rep(at, each = 3L), yi = rep(yi, each = 3L),
                      zone = rep(1:3, length(at)), month = rep(forcing$month[at], each = 3L),
                      weight = rep(1 / lengths(t_visit)[yi], each = 3L),
                      deficit = as.vector(t((45 - av[at, ]) / 20)))
  list(bundle = bundle, forcing = forcing, schedule = sch, mlt = mlt, survey_eff = eff,
       maturity_col = maturity_col, longevity_mode = longevity_mode, acute_tl = acute_tl, gill_tl = gill_tl,
       exposure = eff$cpue_deployments * eff$mean_soak_hours, visit = visit,
       t_visit = at, tau = tau, n = n, init = init, mat0 = init * rep(mature, each = 3L),
       egg0 = outer(pi, stable[seq_len(tau)]), pi = pi, gamma = as.numeric(gamma),
       p_disp = t(pd), surv = matrix(rep(rates$p_surv_month, each = 3L), 3L),
       age = rep(ages, 2L), tl = rates$tl_mm_month, sex = rates$sex,
       birth = which(ages > 0 & ages %% 12 == 0), mat_haz = rates$p_mature_hazard_month,
       mid = mid, deep = deep, do_score = av - rowMeans(av))
}

# Alternative background productivity. H enters R0 linearly. Recompute
# initial age/sex structure as well as the transition schedule. Gillnet
# hazards remain active on the historical calendar after this rescaling.
v1_replacement <- function(ctx) {
  bundle <- ctx$bundle
  h <- bundle$params$egg_hatch_surv_benign/ctx$mlt$R0
  limits <- v1_limits(ctx, "egg_hatch_surv_benign")
  stopifnot(h >= limits[1], h <= limits[2])
  bundle$params$egg_hatch_surv_benign <- h
  out <- .build_v1_static_context(bundle, ctx$forcing, effort = ctx$survey_eff,
                                   maturity_col = ctx$maturity_col,
                                   longevity_mode = ctx$longevity_mode,
                                   acute_tl = ctx$acute_tl, gill_tl = ctx$gill_tl)
  stopifnot(abs(out$mlt$R0 - 1) < 1e-10, abs(out$mlt$lambda_annualized - 1) < 1e-8)
  out
}

# The exposure indexed by row t acts during month t. November census is at
# month start. Visit counts are taken at the end of the representative month.
v1_egg_multipliers <- function(ctx, midpoint) {
  p <- ctx$bundle$params
  multiplier <- function(x) {
    m <- do_survival_modifier(as.numeric(x), midpoint, p$do_egg_logistic_slope,
                              floor = p$egg_hatch_surv_hypoxic_floor,
                              dt = 1/12, ref_duration_yr = ctx$tau/12)
    matrix(m, nrow(x), 3L)
  }
  list(mid = multiplier(ctx$mid), deep = multiplier(ctx$deep))
}

# Linear, density-free hindcast per initial free swimmer. Mature animals
# are a subset of each age-sex-zone cell. The November cohort is propagated
# separately so new entrants cannot inflate mature survival.
v1_project <- function(ctx, egg_half = NA_real_, juv_half = NA_real_, excess = 0,
                       move = 0, pulse = 1, window_end = 4L, trace = FALSE) {
  p <- ctx$bundle$params
  frc <- ctx$forcing
  n <- ctx$n
  tau <- ctx$tau
  stopifnot(window_end %in% c(4L, 7L, 12L), excess >= 0, excess < 1, pulse > 0)
  nt <- frc$n_months
  if (is.na(egg_half)) {
    em <- list(mid = matrix(1, nt, 3), deep = matrix(1, nt, 3))
  } else em <- v1_egg_multipliers(ctx, egg_half)
  jm <- matrix(1, nt, 3L)
  if (!is.na(juv_half)) {
    jm[] <- do_survival_modifier(as.numeric(.65 * ctx$mid + .35 * ctx$deep),
                                 juv_half, p$do_adult_logistic_slope,
                                 floor = .15, dt = 1/12, ref_duration_yr = 1)
  }
  am <- ifelse(frc$year == 2019L & frc$month <= window_end, (1-excess)^(1/window_end), 1)
  if (window_end == 12L) {
    am[] <- 1
    am[match(.v1_months[1:12], frc$dates)] <- (1-excess)^(.v1_days/365)
  }
  gill <- (1 - frc$gillnet_mort_annual)^(1/12)
  mid <- (1-p$egg_depth_deep_share) * ctx$egg0
  deep <- p$egg_depth_deep_share * ctx$egg0
  hatch_step <- p$egg_hatch_surv_benign^(1/tau)
  eggs_per <- p$breeding_prob_baseline * p$wild_eggs_per_mature_female
  a <- ctx$init
  m <- ctx$mat0
  # Shift ages 0 .. n-2 one month, dropping terminal animals.
  prior <- c(seq_len(n-1L), n + seq_len(n-1L))
  juv <- which(ctx$age < 48L)
  adult <- if (is.null(ctx$acute_tl)) which(ctx$age >= 48L) else which(ctx$tl >= ctx$acute_tl)
  gill_free <- if (is.null(ctx$gill_tl)) integer(0) else which(ctx$tl < ctx$gill_tl)
  bd <- c(ctx$birth, n + ctx$birth)
  hazard <- rep(ctx$mat_haz[bd], each = 3L)
  visits <- matrix(0, nrow(ctx$visit), 2*n)
  visit_id <- match(seq_len(nt), ctx$t_visit)
  annual <- matrix(NA_real_, 11L, 4L, dimnames = list(2014:2024, c("all", "mature", "female", "survivors")))
  tel <- numeric(12L)
  t_tags <- match(as.Date("2018-11-01"), frc$dates)
  if (trace) history <- matrix(0, nt, 6, dimnames = list(NULL, c("free", "mat", "laid", "hatched", "egg_loss", "capsules")))
  marked <- NULL
  for (i in seq_len(nt)) {
    yr <- frc$year[i]
    mo <- frc$month[i]
    if (mo == 11L && yr %in% 2014:2024) {
      if (yr > 2014L) annual[yr-2014L, "survivors"] <- sum(marked)
      annual[yr-2013L, 1:3] <- c(sum(a), sum(m), sum(m[, seq_len(n)]))
      marked <- m
    }
    s <- ctx$surv * gill[i]
    if (length(gill_free)) s[, gill_free] <- ctx$surv[, gill_free]
    s[, juv] <- s[, juv] * jm[i, ]
    s[, adult] <- s[, adult] * am[i]
    pd <- ctx$p_disp
    if (move != 0) {
      w <- ctx$pi * exp(move * ctx$do_score[i, ])
      pd <- (1 - ctx$gamma) * diag(3L) + ctx$gamma * matrix(w / sum(w), 3L, 3L)
    }
    advance <- function(x) {
      x[, prior + 1L] <- pd %*% (x[, prior] * s[, prior])
      x[, c(1L, n + 1L)] <- 0
      x
    }
    if (!is.null(marked)) {
      n0 <- sum(marked)
      marked <- advance(marked)
      if (i >= t_tags && i < t_tags + 12L) tel[i-t_tags+1L] <- sum(marked)/n0
    }
    a <- advance(a)
    m <- advance(m)
    m[, bd] <- m[, bd] + (a[, bd] - m[, bd]) * hazard
    if (trace) before <- sum(mid) + sum(deep)
    mid <- mid * (hatch_step * em$mid[i, ])
    deep <- deep * (hatch_step * em$deep[i, ])
    hatch <- mid[, tau] + deep[, tau]
    if (trace) loss <- before - sum(mid) - sum(deep)
    # Pulse is additional recruitment at hatch, outside the incubation ledger.
    recruits <- if (yr %in% 2006:2008) hatch * pulse else hatch
    a[, 1L] <- p$offspring_female_prob * recruits
    a[, n+1L] <- (1-p$offspring_female_prob) * recruits
    laid <- rowSums(m[, ctx$birth, drop = FALSE]) * eggs_per
    mid[, 2:tau] <- mid[, 1:(tau-1L)]
    deep[, 2:tau] <- deep[, 1:(tau-1L)]
    mid[, 1L] <- (1-p$egg_depth_deep_share) * laid
    deep[, 1L] <- p$egg_depth_deep_share * laid
    if (!is.na(visit_id[i])) visits[3L*(visit_id[i]-1L)+1:3, ] <- a
    if (trace) {
      stopifnot(min(m) >= -1e-10, max(m-a) < 1e-10, min(a) >= 0)
      history[i, ] <- c(sum(a), sum(m), sum(laid), sum(hatch), loss, sum(mid)+sum(deep))
    }
  }
  if (any(!is.finite(tel)) || any(tel <= 0 | tel > 1)) stop("Invalid marked-cohort survival")
  # Last boundary is a denominator for trend, with no following interval scored.
  n14 <- ctx$visit$yi == 1L
  gear <- ctx$tl >= p$v1_gear_cut_mm
  sizes <- c(all = sum(visits[n14, ] * ctx$visit$weight[n14]),
             gear = sum(visits[n14, gear] * ctx$visit$weight[n14]))
  list(visits = visits, annual = annual, n14 = sizes, tel = tel,
       history = if (trace) history else NULL)
}
