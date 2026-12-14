# Alternative Macquarie Harbour dissolved-oxygen response models (O1-O4)
# with strict O2 mass-unit accounting (t O2/day), separate demand systems
# (IMAS/EPA 10.3 t/d vs Wallis 4.85 t/d), calendar-weighted flow conservation,
# evolving O4 two-layer O2 mass balance, and time-scaled dose-response curves.

.MONTH_DAYS_NOV_START <- c(30, 31, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31)
.MONTH_SEC_NOV_START <- .MONTH_DAYS_NOV_START * 86400.0

# Analytical equilibrium A2 fraction of 10.3 t/d farm demand remaining effective
# in O3-O4 deep (>15m) habitat: f_A2 = ((1 - k_copio) * eta * w) / (1 + dim_c * eta).
o3_o4_structural_a2_fraction <- function(
    eta = 0.75,
    w = 0.35,
    k_copio = 0.30,
    dim_c = 0.25) {
  ((1.0 - k_copio) * eta * w) / (1.0 + dim_c * eta)
}

# Shape monthly inflows across 12-month 1-Nov water-years while conserving exact
# calendar-weighted annual water volume (sum(q * seconds_in_month), m3) to < 1e-6.
apply_hydro_flow_window <- function(
    river_flow_series,
    dt = 1 / 12,
    flow_window = FALSE,
    shift_frac = 0.20,
    window_max_m3s = 265.0,
    target_flow_m3s = 185.0) {
  q <- as.numeric(river_flow_series)
  if (!isTRUE(flow_window) || dt >= 1 || length(q) < 12L) {
    return(q)
  }
  n_yr <- length(q) %/% 12L
  out <- q
  sec_w <- .MONTH_SEC_NOV_START
  for (y in seq_len(n_yr)) {
    idx <- ((y - 1L) * 12L + 1L):(y * 12L)
    yr_q <- q[idx]
    excess_mask <- yr_q > window_max_m3s
    window_mask <- yr_q >= 195.0 & yr_q <= window_max_m3s
    if (any(excess_mask) && any(window_mask)) {
      w_need_vol <- pmax(0, (yr_q[window_mask] - target_flow_m3s) * sec_w[window_mask])
      e_cap_vol <- pmax(0, yr_q[excess_mask] * shift_frac * sec_w[excess_mask])
      vol_moved <- min(sum(w_need_vol), sum(e_cap_vol))
      if (vol_moved > 0) {
        w_take <- vol_moved * (w_need_vol / sum(w_need_vol))
        e_give <- vol_moved * (e_cap_vol / sum(e_cap_vol))
        yr_q[window_mask] <- yr_q[window_mask] - w_take / sec_w[window_mask]
        yr_q[excess_mask] <- yr_q[excess_mask] + e_give / sec_w[excess_mask]
        out[idx] <- yr_q
      }
    }
  }
  out
}

.sat_mass_tonnes <- function(vol_m3, sal_psu, temp_c) {
  t_k <- as.numeric(temp_c) + 273.15
  s <- as.numeric(sal_psu)
  ln_c <- -139.34411 +
    1.575701e5 / t_k -
    6.642308e7 / (t_k^2) +
    1.243800e10 / (t_k^3) -
    8.621949e11 / (t_k^4) -
    s * (0.017674 - 10.754 / t_k + 2140.7 / (t_k^2))
  c_mgl <- exp(ln_c) # g / m3
  c_mgl * vol_m3 * 1e-6 # tonnes O2
}

simulate_harbour_oxygen <- function(
    tape_step,
    state_phys = list(sed_load_frac = 1.0, flow_carry_m3s = 0.0, o2_mid_t = NULL, o2_deep_t = NULL),
    phys_model = c("O1", "O2", "O3", "O4"),
    demand_system = c("imas_epa", "wallis_lower"),
    action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0),
    params,
    dt = 1) {
  phys_model <- match.arg(phys_model)
  demand_system <- match.arg(demand_system)

  demand_base_tpd <- if (demand_system == "imas_epa") {
    as.numeric(params$aquaculture_o2_demand_tpd)
  } else {
    4.85
  }

  cut_frac <- max(0, min(1, as.numeric(action$farm_load_cut_frac %||% 0)))
  inject_nom_req <- max(0, as.numeric(action$o2_inject_tpd %||% 0))
  outage_prob <- max(0, min(1, as.numeric(action$outage_prob %||% 0)))
  outage_active <- isTRUE(tape_step$u_outage < outage_prob)

  o2_nom_tpd <- if (outage_active) 0 else inject_nom_req
  eff <- max(0, min(1, as.numeric(params$mhop_effective_efficiency)))
  o2_ret_tpd <- o2_nom_tpd * eff

  # Target active load vs benthic sediment legacy demand state
  target_load_frac <- 1.0 - cut_frac
  sed_lag <- max(0.25, as.numeric(params$farm_sediment_recovery_lag_yr))
  sed_prev <- as.numeric(state_phys$sed_load_frac %||% 1.0)
  sed_next <- if (phys_model %in% c("O3", "O4")) {
    target_load_frac + (sed_prev - target_load_frac) * exp(-dt / sed_lag)
  } else {
    target_load_frac
  }

  wc_share <- 0.35
  sed_share <- 0.65
  farm_load_tpd <- demand_base_tpd * (wc_share * target_load_frac + sed_share * sed_next)

  plume_overlap <- max(0, min(1, as.numeric(params$o2_plume_habitat_overlap)))
  o2_copio_loss_tpd <- 0.0

  if (phys_model == "O1") {
    o2_hab_tpd <- o2_ret_tpd
  } else {
    dim_factor <- 1 / (1 + 0.25 * (o2_ret_tpd / demand_base_tpd))
    if (phys_model == "O2") {
      o2_hab_tpd <- min(o2_ret_tpd, o2_ret_tpd * plume_overlap * dim_factor)
    } else {
      k_copio <- 0.30
      o2_copio_loss_tpd <- min(o2_ret_tpd, k_copio * sed_next * o2_ret_tpd)
      o2_avail_tpd <- max(0, o2_ret_tpd - o2_copio_loss_tpd)
      o2_hab_tpd <- min(o2_avail_tpd, o2_avail_tpd * plume_overlap * dim_factor)
    }
  }
  o2_hab_tpd <- max(0, min(o2_ret_tpd, o2_hab_tpd))

  do_pre_deep <- as.numeric(params$do_baseline_pre2009_pct)
  do_deg_mid_deep <- as.numeric(params$do_degraded_2014_2022_pct)
  alpha_farm <- max(0.05, min(1.0, as.numeric(params$do_farm_attributable_frac)))

  max_anthro_drop <- (do_pre_deep - do_deg_mid_deep)
  unatt_drop <- max_anthro_drop * (1 - alpha_farm)
  farm_drop_full <- max_anthro_drop * alpha_farm

  load_ratio <- farm_load_tpd / demand_base_tpd
  if (phys_model == "O1") {
    net_frac_mid <- max(0, load_ratio - (o2_hab_tpd / demand_base_tpd))
    net_frac_deep <- net_frac_mid
  } else {
    net_frac_mid <- max(0, load_ratio)
    net_frac_deep <- max(0, load_ratio - (o2_hab_tpd / demand_base_tpd))
  }

  temp_c <- as.numeric(tape_step$temp_c)
  solubility_loss <- if (phys_model == "O4") max(0, (temp_c - 15.0) * 0.8) else 0.0

  z_b <- as.numeric(tape_step$z_basin)
  z_i <- as.numeric(tape_step$z_inflow)
  sd_do <- as.numeric(params$do_env_sd_pct)

  if (phys_model == "O1") {
    r_c <- sqrt(max(0, params$do_zone_corr))
    zone_anoms <- sd_do * (r_c * z_b + sqrt(max(0, 1 - r_c^2)) * c(0.4, 0.0, -0.4) * z_i)
  } else {
    zone_anoms <- sd_do * c(
      MH_TableHead = 0.88 * z_b - 0.15 * z_i,
      MH_SwanBasin = 0.78 * z_b + 0.10 * z_i,
      MH_WHA = 0.35 * z_b + 0.65 * z_i
    )
  }

  base_shallow <- 94.0 - 0.15 * max_anthro_drop * load_ratio - solubility_loss
  do_pre_mid <- 78.0
  do_deg_mid <- 58.0
  mid_anthro_drop <- do_pre_mid - do_deg_mid
  mid_unatt_drop <- mid_anthro_drop * (1 - alpha_farm)
  mid_farm_drop_full <- mid_anthro_drop * alpha_farm

  # Initialize and step evolving two-layer compartment O2 mass inventory in O4
  recharge_open <- FALSE
  m_mid_next <- NA_real_
  m_deep_next <- NA_real_
  o2_rech_tpd <- 0.0
  o2_nat_deep_tpd <- 0.0
  o2_net_deep_tpd <- 0.0
  closure_err_t <- 0.0

  if (phys_model == "O4") {
    dt_days <- as.numeric(dt) * 365.25
    # Active basin compartment volumes (m3) & Benson-Krause capacity (tonnes O2)
    v_mid <- 0.85e9
    v_deep <- 0.65e9
    m_sat_mid <- .sat_mass_tonnes(v_mid, 18.0, temp_c)
    m_sat_deep <- .sat_mass_tonnes(v_deep, 30.25, temp_c)

    # Mid-layer (5-15m): zero direct deep-wheel MHOP injection, faster turnover (~38 d)
    eq_mid_pct <- min(do_pre_mid, do_pre_mid - mid_unatt_drop - mid_farm_drop_full * net_frac_mid)
    m_eq_mid <- (eq_mid_pct / 100.0) * m_sat_mid
    m_mid_prev <- state_phys$o2_mid_t
    if (is.null(m_mid_prev) || !is.finite(m_mid_prev)) {
      m_mid_prev <- (do_deg_mid / 100.0) * m_sat_mid
    }
    k_mid <- 1.0 / 38.0
    m_mid_next <- max(0, min(m_sat_mid, m_eq_mid + (m_mid_prev - m_eq_mid) * exp(-k_mid * dt_days)))

    # Deep-layer (>15m): explicit linear O2 mass ODE solving fluxes in t O2/day
    # dM/dt = k_mix * (M_pre - M) - U_unatt - F_farm + F_mhop + k_rech * (M_ocean - M)
    recharge_open <- isTRUE(
      tape_step$river_flow_m3s < params$recharge_flow_threshold_m3s &&
        tape_step$halocline_m <= params$recharge_halocline_max_m
    )
    # Match deep sensitivity: 10.3 t/d removes 0.70 * (55 - 28) = 18.9% sat at steady state
    k_mix <- demand_base_tpd / ((farm_drop_full / 100.0) * m_sat_deep)
    m_pre_deep <- (do_pre_deep / 100.0) * m_sat_deep
    u_unatt_tpd <- k_mix * ((unatt_drop / 100.0) * m_sat_deep)
    strat_sink_tpd <- if (!recharge_open) {
      k_mix * (0.025 * m_sat_deep)
    } else {
      0.0
    }
    k_rech <- if (recharge_open) 0.018 else 0.0
    m_ocean_deep <- 0.80 * m_sat_deep

    a_in <- k_mix * m_pre_deep + k_rech * m_ocean_deep + o2_hab_tpd -
      u_unatt_tpd - farm_load_tpd - strat_sink_tpd
    r_loss <- k_mix + k_rech
    m_eq_deep <- a_in / r_loss
    m_deep_prev <- state_phys$o2_deep_t
    if (is.null(m_deep_prev) || !is.finite(m_deep_prev)) {
      m_deep_prev <- (do_deg_mid_deep / 100.0) * m_sat_deep
    }

    m_deep_raw <- m_eq_deep + (m_deep_prev - m_eq_deep) * exp(-r_loss * dt_days)
    m_deep_next <- max(0, min(m_sat_deep, m_deep_raw))
    # Cap upward mean anthropogenic equilibrium above pre-2009 unless marine recharge is open
    if (!recharge_open && (m_deep_next / m_sat_deep * 100.0) > do_pre_deep) {
      m_deep_next <- (do_pre_deep / 100.0) * m_sat_deep
    }

    o2_net_deep_tpd <- (m_deep_next - m_deep_prev) / dt_days
    # Analytical step-mean recharge & natural exchange fluxes
    m_bar_deep <- if (abs(r_loss * dt_days) > 1e-9) {
      m_eq_deep + (m_deep_prev - m_eq_deep) * (1 - exp(-r_loss * dt_days)) / (r_loss * dt_days)
    } else {
      0.5 * (m_deep_prev + m_deep_next)
    }
    o2_rech_tpd <- k_rech * (m_ocean_deep - m_bar_deep)
    o2_nat_deep_tpd <- k_mix * (m_pre_deep - m_bar_deep) - u_unatt_tpd - strat_sink_tpd
    closure_err_t <- (m_deep_next - m_deep_prev) - o2_net_deep_tpd * dt_days

    base_mid <- (m_mid_next / m_sat_mid) * 100.0
    base_deep <- (m_deep_next / m_sat_deep) * 100.0
  } else {
    base_mid <- min(do_pre_mid, do_pre_mid - mid_unatt_drop - mid_farm_drop_full * net_frac_mid - solubility_loss)
    base_deep <- do_pre_deep - unatt_drop - farm_drop_full * net_frac_deep - solubility_loss
    base_deep <- min(do_pre_deep, base_deep)
  }

  do_mat <- matrix(0, nrow = 3L, ncol = 3L,
                   dimnames = list(c("MH_TableHead", "MH_SwanBasin", "MH_WHA"),
                                   c("0-5m", "5-15m", ">15m")))
  do_mat[, "0-5m"] <- pmax(0, pmin(100, base_shallow + 0.35 * zone_anoms))
  do_mat[, "5-15m"] <- pmax(0, pmin(100, base_mid + 0.75 * zone_anoms))
  do_mat[, ">15m"] <- pmax(0, pmin(100, base_deep + 1.00 * zone_anoms))

  list(
    do_mat = do_mat,
    ledger = list(
      phys_model = phys_model,
      demand_system = demand_system,
      o2_demand_base_tpd = demand_base_tpd,
      o2_farm_load_tpd = farm_load_tpd,
      o2_injected_nom_tpd = o2_nom_tpd,
      o2_retained_tpd = o2_ret_tpd,
      o2_copiotroph_loss_tpd = o2_copio_loss_tpd,
      o2_habitat_eff_tpd = o2_hab_tpd,
      o2_net_balance_tpd = farm_load_tpd - o2_hab_tpd,
      o2_mid_inventory_t = m_mid_next,
      o2_deep_inventory_t = m_deep_next,
      o2_marine_recharge_tpd = o2_rech_tpd,
      o2_nat_exchange_deep_tpd = o2_nat_deep_tpd,
      o2_net_flux_deep_tpd = o2_net_deep_tpd,
      o2_mass_closure_err_t = closure_err_t,
      sed_load_frac = sed_next,
      recharge_open = recharge_open,
      outage_active = outage_active,
      river_flow_m3s = as.numeric(tape_step$river_flow_m3s),
      halocline_m = as.numeric(tape_step$halocline_m)
    ),
    state_phys = list(
      sed_load_frac = sed_next,
      flow_carry_m3s = 0.0,
      o2_mid_t = m_mid_next,
      o2_deep_t = m_deep_next
    )
  )
}

# Scale reference-horizon (e.g., 7-month incubation or 1-year survival) DO modifier
# cleanly onto step duration dt so sub-annual stepping reproduces the exact target horizon.
do_survival_modifier <- function(
    do_pct,
    half_pct,
    slope,
    floor = 0.0,
    mode = c("logistic", "deficit_hazard"),
    temp_c = 15.0,
    dt = 1 / 12,
    ref_duration_yr = 1.0) {
  mode <- match.arg(mode)
  step_scale <- as.numeric(dt) / as.numeric(ref_duration_yr)
  if (mode == "logistic") {
    raw_ref <- stats::plogis(slope * (do_pct - half_pct))
    m_ref <- pmax(0, pmin(1, floor + (1 - floor) * raw_ref))
    return(ifelse(m_ref <= 0, ifelse(dt > 0, 0, 1), m_ref^step_scale))
  }
  # Cumulative O2-deficit x temperature hazard integral normalized to ref_duration_yr
  crit_do <- half_pct + 8.0
  deficit <- pmax(0, (crit_do - do_pct) / crit_do)^1.5 * exp(0.06 * (temp_c - 15.0))
  kappa <- 3.2
  m_ref <- pmax(floor, pmin(1, exp(-kappa * deficit)))
  ifelse(m_ref <= 0, ifelse(dt > 0, 0, 1), m_ref^step_scale)
}

compute_do_survival_multipliers <- function(
    do_mat,
    temp_c,
    params,
    dt,
    incubation_months = 7L,
    do_response_mode = c("logistic", "deficit_hazard")) {
  do_response_mode <- match.arg(do_response_mode)
  inc_yr <- max(1 / 12, as.numeric(incubation_months) / 12.0)
  # Eggs only experience DO during incubation duration min(dt, inc_yr), even in dt = 1 yr steps
  egg_dt <- min(as.numeric(dt), inc_yr)

  egg_deep <- do_survival_modifier(
    do_mat[, ">15m"],
    half_pct = params$do_egg_half_surv_pct,
    slope = params$do_egg_logistic_slope,
    floor = params$egg_hatch_surv_hypoxic_floor,
    mode = do_response_mode,
    temp_c = temp_c,
    dt = egg_dt,
    ref_duration_yr = inc_yr
  )
  # Shallow/mid benthic capsules sit below brackish 0-5m halocline (5-15m DO)
  egg_shal <- do_survival_modifier(
    do_mat[, "5-15m"],
    half_pct = params$do_egg_half_surv_pct,
    slope = params$do_egg_logistic_slope,
    floor = params$egg_hatch_surv_hypoxic_floor,
    mode = do_response_mode,
    temp_c = temp_c,
    dt = egg_dt,
    ref_duration_yr = inc_yr
  )
  names(egg_deep) <- rownames(do_mat)
  names(egg_shal) <- rownames(do_mat)

  juv_do <- 0.65 * do_mat[, "5-15m"] + 0.35 * do_mat[, ">15m"]
  adult_do <- 0.75 * do_mat[, "5-15m"] + 0.25 * do_mat[, ">15m"]
  juv_half <- 0.5 * (params$do_adult_half_surv_pct + params$do_egg_half_surv_pct)

  juv_mult <- do_survival_modifier(
    juv_do,
    half_pct = juv_half,
    slope = params$do_adult_logistic_slope,
    floor = 0.15,
    mode = do_response_mode,
    temp_c = temp_c,
    dt = dt,
    ref_duration_yr = 1.0
  )
  adult_mult <- do_survival_modifier(
    adult_do,
    half_pct = params$do_adult_half_surv_pct,
    slope = params$do_adult_logistic_slope,
    floor = 0.25,
    mode = do_response_mode,
    temp_c = temp_c,
    dt = dt,
    ref_duration_yr = 1.0
  )
  names(juv_mult) <- rownames(do_mat)
  names(adult_mult) <- rownames(do_mat)

  list(
    egg_deep = egg_deep,
    egg_shallow = egg_shal,
    juv = juv_mult,
    adult = adult_mult
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x
