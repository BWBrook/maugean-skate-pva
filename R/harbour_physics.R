# Alternative Macquarie Harbour dissolved-oxygen response models (O1-O4)
# with strict O2 mass-unit accounting (t O2/day), separate demand systems
# (IMAS/EPA 10.3 t/d vs Wallis 4.85 t/d), flow conservation, and dose-response curves.

apply_hydro_flow_window <- function(
    river_flow_series,
    dt = 1 / 12,
    flow_window = FALSE,
    shift_frac = 0.15) {
  q <- as.numeric(river_flow_series)
  if (!isTRUE(flow_window) || dt >= 1 || length(q) < 12L) {
    return(q)
  }
  # Shape monthly inflows across 12-month water-years while conserving exact annual volume:
  # draw peak wet winter discharge (>300 m3/s) into marginal transitional windows (targeting <200 m3/s)
  n_yr <- length(q) %/% 12L
  out <- q
  for (y in seq_len(n_yr)) {
    idx <- ((y - 1L) * 12L + 1L):(y * 12L)
    yr_q <- q[idx]
    excess_mask <- yr_q > 320
    # Marginal windows between 200 and 240 m3/s can be nudged below 200 m3/s
    window_mask <- yr_q >= 200 & yr_q <= 260
    if (any(excess_mask) && any(window_mask)) {
      # Move water FROM marginal windows TO wet winter peaks so windows dip below 200 m3/s
      # while conserving exact annual sum(yr_q)!
      need <- sum(pmax(0, yr_q[window_mask] - 190))
      cap <- sum(yr_q[excess_mask] * shift_frac)
      moved <- min(need, cap)
      if (moved > 0) {
        w_rel <- pmax(0, yr_q[window_mask] - 190)
        e_rel <- yr_q[excess_mask]
        yr_q[window_mask] <- yr_q[window_mask] - moved * (w_rel / sum(w_rel))
        yr_q[excess_mask] <- yr_q[excess_mask] + moved * (e_rel / sum(e_rel))
      }
      out[idx] <- yr_q
    }
  }
  out
}

simulate_harbour_oxygen <- function(
    tape_step,
    state_phys = list(sed_load_frac = 1.0, flow_carry_m3s = 0.0),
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

  # Separate water-column respiration vs legacy benthic demand (sum = farm_load_tpd at equilibrium)
  wc_share <- 0.35
  sed_share <- 0.65
  farm_load_tpd <- demand_base_tpd * (wc_share * target_load_frac + sed_share * sed_next)

  # Compute habitat-effective O2 offset and drawdown per model O1..O4 (strictly conserved)
  plume_overlap <- max(0, min(1, as.numeric(params$o2_plume_habitat_overlap)))
  o2_copio_loss_tpd <- 0.0

  if (phys_model == "O1") {
    o2_hab_tpd <- o2_ret_tpd
  } else {
    # Plume reaches deep (>15m) habitat with diminishing returns as injection scales
    dim_factor <- 1 / (1 + 0.25 * (o2_ret_tpd / demand_base_tpd))
    if (phys_model == "O2") {
      o2_hab_tpd <- min(o2_ret_tpd, o2_ret_tpd * plume_overlap * dim_factor)
    } else {
      # O3 & O4: copiotroph microbial drawdown consumes fraction of injected O2
      # strictly proportional to labile substrate (sed_next) and bounded <= o2_ret_tpd
      k_copio <- 0.30
      o2_copio_loss_tpd <- min(o2_ret_tpd, k_copio * sed_next * o2_ret_tpd)
      o2_avail_tpd <- max(0, o2_ret_tpd - o2_copio_loss_tpd)
      o2_hab_tpd <- min(o2_avail_tpd, o2_avail_tpd * plume_overlap * dim_factor)
    }
  }

  # Strict mass-unit conservation invariants: 0 <= o2_hab <= o2_ret <= o2_nom
  o2_hab_tpd <- max(0, min(o2_ret_tpd, o2_hab_tpd))

  # Convert net demand balance into DO% saturation across 3 zones x 3 depth strata
  # Pre-2009 reference DO (55% mid-deep; 85% surface 0-5m); degraded baseline 28% at full demand
  do_pre_deep <- as.numeric(params$do_baseline_pre2009_pct)
  do_deg_mid_deep <- as.numeric(params$do_degraded_2014_2022_pct)
  alpha_farm <- max(0.05, min(1.0, as.numeric(params$do_farm_attributable_frac)))

  # Maximum delta DO (% sat) attributable to farms at full baseline load
  max_anthro_drop <- (do_pre_deep - do_deg_mid_deep)
  unatt_drop <- max_anthro_drop * (1 - alpha_farm)
  farm_drop_full <- max_anthro_drop * alpha_farm

  load_ratio <- farm_load_tpd / demand_base_tpd
  # Anthropogenic net farm penalty (capped so oxygenation can recover only anthropogenic deficit)
  if (phys_model == "O1") {
    net_frac_mid <- max(0, load_ratio - (o2_hab_tpd / demand_base_tpd))
    net_frac_deep <- net_frac_mid
  } else {
    # O2-O4: ~30 m deep injection puts ZERO direct plume offset into 5-15m stratum!
    net_frac_mid <- max(0, load_ratio)
    net_frac_deep <- max(0, load_ratio - (o2_hab_tpd / demand_base_tpd))
  }

  # Recharge & warming modulation in O4
  recharge_open <- FALSE
  recharge_bonus <- 0.0
  solubility_loss <- 0.0
  if (phys_model == "O4") {
    recharge_open <- isTRUE(
      tape_step$river_flow_m3s < params$recharge_flow_threshold_m3s &&
        tape_step$halocline_m <= params$recharge_halocline_max_m
    )
    recharge_bonus <- if (recharge_open) 6.5 else -2.5
    # Warming reduces DO saturation ~0.35 % sat per +1 C above 15 C baseline
    solubility_loss <- max(0, (as.numeric(tape_step$temp_c) - 15.0) * 0.8)
  }

  # Two-factor spatial covariance vs uniform correlation in O1
  z_b <- as.numeric(tape_step$z_basin)
  z_i <- as.numeric(tape_step$z_inflow)
  sd_do <- as.numeric(params$do_env_sd_pct)

  if (phys_model == "O1") {
    r_c <- sqrt(max(0, params$do_zone_corr))
    zone_anoms <- sd_do * (r_c * z_b + sqrt(max(0, 1 - r_c^2)) * c(0.4, 0.0, -0.4) * z_i)
  } else {
    # Deep basin sites (TH, SB) co-vary strongly; WHA anti-correlates with Gordon inflow
    zone_anoms <- sd_do * c(
      MH_TableHead = 0.88 * z_b - 0.15 * z_i,
      MH_SwanBasin = 0.78 * z_b + 0.10 * z_i,
      MH_WHA = 0.35 * z_b + 0.65 * z_i
    )
  }

  base_shallow <- 82.0 - 0.25 * max_anthro_drop * load_ratio - solubility_loss
  base_mid <- do_pre_deep - unatt_drop - farm_drop_full * net_frac_mid - solubility_loss
  base_deep <- do_pre_deep - unatt_drop - farm_drop_full * net_frac_deep + recharge_bonus - solubility_loss

  # Enforce pre-2009 anthropogenic equilibrium cap on mean anthropogenic gain before weather anomaly
  base_mid <- min(do_pre_deep, base_mid)
  if (!recharge_open) {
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
      sed_load_frac = sed_next,
      recharge_open = recharge_open,
      outage_active = outage_active,
      river_flow_m3s = as.numeric(tape_step$river_flow_m3s)
    ),
    state_phys = list(sed_load_frac = sed_next, flow_carry_m3s = 0.0)
  )
}

do_survival_modifier <- function(
    do_pct,
    half_pct,
    slope,
    floor = 0.0,
    mode = c("logistic", "deficit_hazard"),
    temp_c = 15.0,
    dt = 1 / 12) {
  mode <- match.arg(mode)
  if (mode == "logistic") {
    raw <- stats::plogis(slope * (do_pct - half_pct))
    return(pmax(0, pmin(1, floor + (1 - floor) * raw)))
  }
  # Cumulative O2-deficit x temperature hazard integral: S/S0 = exp(-kappa * D)
  crit_do <- half_pct + 8.0
  deficit <- pmax(0, (crit_do - do_pct) / crit_do)^1.5 * exp(0.06 * (temp_c - 15.0))
  kappa <- 3.2
  raw <- exp(-kappa * deficit * dt * 12)
  pmax(floor, pmin(1, raw))
}

`%||%` <- function(x, y) if (is.null(x)) y else x
