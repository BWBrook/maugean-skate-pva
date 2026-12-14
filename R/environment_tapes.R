# Shared pre-generated exogenous environmental & catastrophe CRN tapes
# cleanly decoupling climate/hydrology/catastrophe draws from demographic RNG.
# Phase 3B.1:
# - Replicate-indexed & step-prefix-preserving RNG streams (expanding n_runs or n_steps keeps prefixes bit-identical)
# - Independent wind/stratification halocline anomalies so river_flow < 200 and halocline <= 6 bind non-redundantly
# - End-to-end hydro flow-window transformation and time-scaled zone x depth DO survival multipliers

.with_isolated_rng <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

generate_exogenous_tapes <- function(
    n_runs,
    n_steps,
    dt = 1,
    params,
    seed = 202612L,
    climate_regime = c("baseline", "adverse_wet")) {
  climate_regime <- match.arg(climate_regime)
  n_runs <- as.integer(n_runs)
  n_steps <- as.integer(n_steps)
  dt <- as.numeric(dt)

  phi_dt <- params$do_ar1_phi^dt
  innov_sd <- sqrt(max(0, 1 - phi_dt^2))
  q_mean <- params$river_flow_mean_m3s
  if (climate_regime == "adverse_wet") {
    q_mean <- q_mean * 1.25
  }
  trend_rate <- params$warming_trend_c_per_decade / 10.0

  step_idx <- seq.int(0L, n_steps - 1L)
  if (dt < 1) {
    mo <- (step_idx %% 12L) + 1L
    seas_flow <- ifelse(mo >= 5L & mo <= 10L, 1.15, 0.85)
    seas_temp <- ifelse(mo <= 6L, 1.5, -1.5)
  } else {
    seas_flow <- rep(1.0, n_steps)
    seas_temp <- rep(0.0, n_steps)
  }

  z_basin <- matrix(0, nrow = n_runs, ncol = n_steps)
  z_inflow <- matrix(0, nrow = n_runs, ncol = n_steps)
  z_halo <- matrix(0, nrow = n_runs, ncol = n_steps)
  u_cat <- matrix(0, nrow = n_runs, ncol = n_steps)
  u_out <- matrix(0, nrow = n_runs, ncol = n_steps)
  flow_mat <- matrix(0, nrow = n_runs, ncol = n_steps)
  halo_mat <- matrix(0, nrow = n_runs, ncol = n_steps)
  temp_mat <- matrix(0, nrow = n_runs, ncol = n_steps)

  # Replicate-indexed and step-sequential draws preserve prefixes under n_runs or n_steps expansion
  for (r in seq_len(n_runs)) {
    seed_r <- as.integer(((as.numeric(seed) + 100003 * r) %% 2147483646) + 1)
    .with_isolated_rng(seed_r, {
      cur_b <- 0
      cur_i <- 0
      for (j in seq_len(n_steps)) {
        if (j == 1L) {
          cur_b <- stats::rnorm(1L, 0, 1)
          cur_i <- stats::rnorm(1L, 0, 1)
        } else {
          cur_b <- phi_dt * cur_b + stats::rnorm(1L, 0, innov_sd)
          cur_i <- phi_dt * cur_i + stats::rnorm(1L, 0, innov_sd)
        }
        zh <- stats::rnorm(1L, 0, 1)
        uc <- stats::runif(1L)
        uo <- stats::runif(1L)

        z_basin[r, j] <- cur_b
        z_inflow[r, j] <- cur_i
        z_halo[r, j] <- zh
        u_cat[r, j] <- uc
        u_out[r, j] <- uo

        flow_j <- max(80.0, q_mean * seas_flow[j] * exp(0.28 * cur_i))
        flow_mat[r, j] <- flow_j
        # Non-redundant halocline combining discharge + independent wind/mixing stratification shock
        halo_mat[r, j] <- max(2.5, min(11.0, 5.8 + 0.012 * (flow_j - 200.0) + 1.10 * zh))
        yr <- step_idx[j] * dt
        temp_mat[r, j] <- 15.0 + seas_temp[j] + trend_rate * yr + 0.35 * cur_b
      }
    })
  }

  list(
    n_runs = n_runs,
    n_steps = n_steps,
    dt = dt,
    seed = as.integer(seed),
    climate_regime = climate_regime,
    z_basin = z_basin,
    z_inflow = z_inflow,
    z_halo = z_halo,
    u_catastrophe = u_cat,
    u_outage = u_out,
    river_flow_m3s = flow_mat,
    halocline_m = halo_mat,
    temp_c = temp_mat
  )
}

.default_do_globals <- function() {
  list(
    egg_surv_deep_th = 1.0, egg_surv_deep_sb = 1.0, egg_surv_deep_wha = 1.0,
    egg_surv_shal_th = 1.0, egg_surv_shal_sb = 1.0, egg_surv_shal_wha = 1.0,
    juv_surv_th = 1.0, juv_surv_sb = 1.0, juv_surv_wha = 1.0,
    adult_surv_th = 1.0, adult_surv_sb = 1.0, adult_surv_wha = 1.0
  )
}

make_tape_environment_process <- function(
    tape,
    params,
    dt = 1,
    phys_model = NULL,
    demand_system = c("imas_epa", "wallis_lower"),
    action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0),
    incubation_months = 7L,
    do_response_mode = c("logistic", "deficit_hazard")) {
  demand_system <- match.arg(demand_system)
  do_response_mode <- match.arg(do_response_mode)

  # Apply hydro flow-window management directly onto a local tape copy so it propagates into O4 physics
  tape_eff <- tape
  if (isTRUE(action$hydro_flow_window) && dt < 1 && !is.null(tape$river_flow_m3s)) {
    q_orig <- tape$river_flow_m3s
    q_new <- q_orig
    h_new <- tape$halocline_m
    for (r in seq_len(nrow(q_orig))) {
      q_r <- apply_hydro_flow_window(q_orig[r, ], dt = dt, flow_window = TRUE)
      q_new[r, ] <- q_r
      if (!is.null(tape$z_halo)) {
        h_new[r, ] <- pmax(2.5, pmin(11.0, 5.8 + 0.012 * (q_r - 200.0) + 1.10 * tape$z_halo[r, ]))
      } else {
        h_new[r, ] <- pmax(2.5, pmin(11.0, tape$halocline_m[r, ] + 0.012 * (q_r - q_orig[r, ])))
      }
    }
    tape_eff$river_flow_m3s <- q_new
    tape_eff$halocline_m <- h_new
  }

  writes <- c(
    "globals.month_in_year", "globals.season",
    "globals.do_shallow", "globals.do_mid", "globals.do_deep",
    "globals.egg_surv_month_deep", "globals.egg_surv_month_shallow",
    "globals.egg_surv_deep_th", "globals.egg_surv_deep_sb", "globals.egg_surv_deep_wha",
    "globals.egg_surv_shal_th", "globals.egg_surv_shal_sb", "globals.egg_surv_shal_wha",
    "globals.juv_surv_th", "globals.juv_surv_sb", "globals.juv_surv_wha",
    "globals.adult_surv_th", "globals.adult_surv_sb", "globals.adult_surv_wha"
  )
  if (!is.null(phys_model)) {
    writes <- c(writes, "globals.phys_state", "globals.phys_ledger", "globals.do_matrix")
  }

  OpenPVA::pva_process(
    name = "tape_environment",
    run = function(state, context, p_run) {
      r_idx <- as.integer(context$run)
      t_idx <- as.integer(context$time) + 1L
      if (r_idx > nrow(p_run$tape$z_basin) || t_idx > ncol(p_run$tape$z_basin)) {
        stop("Exogenous tape index out of bounds for run/time", call. = FALSE)
      }

      month_in_year <- if (p_run$dt < 1) as.integer(context$time %% 12L) + 1L else 1L
      season <- if (p_run$dt >= 1) "annual" else if (month_in_year <= 6L) "warm" else "cool"
      state$globals$month_in_year <- month_in_year
      state$globals$season <- season

      tape_step <- list(
        z_basin = p_run$tape$z_basin[r_idx, t_idx],
        z_inflow = p_run$tape$z_inflow[r_idx, t_idx],
        river_flow_m3s = p_run$tape$river_flow_m3s[r_idx, t_idx],
        halocline_m = p_run$tape$halocline_m[r_idx, t_idx],
        temp_c = p_run$tape$temp_c[r_idx, t_idx],
        u_outage = p_run$tape$u_outage[r_idx, t_idx],
        month_in_year = month_in_year
      )

      if (is.null(p_run$phys_model)) {
        do_b <- p_run$params$do_baseline_pre2009_pct
        state$globals$do_shallow <- do_b
        state$globals$do_mid <- do_b
        state$globals$do_deep <- do_b
        state$globals$egg_surv_month_deep <- NULL
        state$globals$egg_surv_month_shallow <- NULL
        state$globals$egg_surv_deep_th <- 1.0
        state$globals$egg_surv_deep_sb <- 1.0
        state$globals$egg_surv_deep_wha <- 1.0
        state$globals$egg_surv_shal_th <- 1.0
        state$globals$egg_surv_shal_sb <- 1.0
        state$globals$egg_surv_shal_wha <- 1.0
        state$globals$juv_surv_th <- 1.0
        state$globals$juv_surv_sb <- 1.0
        state$globals$juv_surv_wha <- 1.0
        state$globals$adult_surv_th <- 1.0
        state$globals$adult_surv_sb <- 1.0
        state$globals$adult_surv_wha <- 1.0
        return(OpenPVA::pva_result(state))
      }

      prev_phys <- state$globals$phys_state
      if (is.null(prev_phys)) {
        prev_phys <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0, o2_mid_t = NULL, o2_deep_t = NULL)
      }

      out <- simulate_harbour_oxygen(
        tape_step = tape_step,
        state_phys = prev_phys,
        phys_model = p_run$phys_model,
        demand_system = p_run$demand_system,
        action = p_run$action,
        params = p_run$params,
        dt = p_run$dt
      )
      state$globals$phys_state <- out$state_phys
      state$globals$phys_ledger <- out$ledger
      state$globals$do_matrix <- out$do_mat
      state$globals$do_shallow <- mean(out$do_mat[, "0-5m"])
      state$globals$do_mid <- mean(out$do_mat[, "5-15m"])
      state$globals$do_deep <- mean(out$do_mat[, ">15m"])

      mults <- compute_do_survival_multipliers(
        do_mat = out$do_mat,
        temp_c = tape_step$temp_c,
        params = p_run$params,
        dt = p_run$dt,
        incubation_months = p_run$incubation_months,
        do_response_mode = p_run$do_response_mode
      )
      state$globals$egg_surv_month_deep <- mults$egg_deep
      state$globals$egg_surv_month_shallow <- mults$egg_shallow
      state$globals$egg_surv_deep_th <- unname(mults$egg_deep[["MH_TableHead"]])
      state$globals$egg_surv_deep_sb <- unname(mults$egg_deep[["MH_SwanBasin"]])
      state$globals$egg_surv_deep_wha <- unname(mults$egg_deep[["MH_WHA"]])
      state$globals$egg_surv_shal_th <- unname(mults$egg_shallow[["MH_TableHead"]])
      state$globals$egg_surv_shal_sb <- unname(mults$egg_shallow[["MH_SwanBasin"]])
      state$globals$egg_surv_shal_wha <- unname(mults$egg_shallow[["MH_WHA"]])
      state$globals$juv_surv_th <- unname(mults$juv[["MH_TableHead"]])
      state$globals$juv_surv_sb <- unname(mults$juv[["MH_SwanBasin"]])
      state$globals$juv_surv_wha <- unname(mults$juv[["MH_WHA"]])
      state$globals$adult_surv_th <- unname(mults$adult[["MH_TableHead"]])
      state$globals$adult_surv_sb <- unname(mults$adult[["MH_SwanBasin"]])
      state$globals$adult_surv_wha <- unname(mults$adult[["MH_WHA"]])

      OpenPVA::pva_result(state)
    },
    params = list(
      tape = tape_eff, params = params, dt = dt,
      phys_model = phys_model, demand_system = demand_system, action = action,
      incubation_months = incubation_months, do_response_mode = do_response_mode
    ),
    writes = writes,
    description = "Replay decoupled exogenous environmental/hydrology CRN tape, optional O1-O4 physics, and coupled DO survival multipliers.",
    role = "environment"
  )
}

make_tape_catastrophe_process <- function(
    tape,
    p_adult_excess,
    k_juv,
    k_egg,
    prob_annual,
    dt = 1,
    warm_only = (dt < 1),
    acute_hypoxia_mode = c("unresolved_catastrophe", "resolved_do_extremes"),
    has_stage_field = FALSE,
    incubation_months = 7L) {
  acute_hypoxia_mode <- match.arg(acute_hypoxia_mode)
  if (acute_hypoxia_mode == "resolved_do_extremes" && prob_annual > 0) {
    stop(
      "Cannot combine unresolved catastrophe mortality with resolved_do_extremes; ",
      "set catastrophe_annual_prob = 0 or acute_hypoxia_mode = 'unresolved_catastrophe'",
      call. = FALSE
    )
  }

  req <- c("population.alive", "population.age")
  if (isTRUE(has_stage_field)) req <- c(req, "population.stage")

  OpenPVA::pva_process(
    name = "tape_catastrophe",
    run = function(state, context, p_run) {
      r_idx <- as.integer(context$run)
      t_idx <- as.integer(context$time) + 1L
      u <- p_run$tape$u_catastrophe[r_idx, t_idx]

      chance <- if (p_run$dt >= 1) {
        p_run$prob_annual
      } else if (isTRUE(p_run$warm_only)) {
        if ((as.integer(context$time) %% 12L) < 6L) 1 - (1 - p_run$prob_annual)^(1 / 6) else 0
      } else {
        1 - (1 - p_run$prob_annual)^p_run$dt
      }

      occurs <- (u < chance)
      state$globals$catastrophe_event <- occurs
      n_died <- 0L

      if (occurs) {
        pop <- state$population
        if (isTRUE(p_run$has_stage_field)) {
          is_egg <- pop$stage == "egg"
          is_juv <- !is_egg & ((pop$age - p_run$incubation_months) < 48L)
          m_egg <- 1 - (1 - p_run$p_adult_excess)^p_run$k_egg
          m_juv <- 1 - (1 - p_run$p_adult_excess)^p_run$k_juv
          risk <- ifelse(is_egg, m_egg, ifelse(is_juv, m_juv, p_run$p_adult_excess))
        } else {
          m_juv <- 1 - (1 - p_run$p_adult_excess)^p_run$k_juv
          risk <- ifelse(pop$age < 4L, m_juv, p_run$p_adult_excess)
        }
        died <- which(stats::runif(length(pop$id)) < risk)
        n_died <- as.integer(length(died))
        if (n_died > 0L) {
          state$population$alive[died] <- FALSE
        }
      }

      OpenPVA::pva_result(
        state,
        events = OpenPVA::pva_events(c("catastrophe", "death"), c(as.numeric(occurs), n_died), "catastrophe_event")
      )
    },
    params = list(
      tape = tape, p_adult_excess = p_adult_excess, k_juv = k_juv,
      k_egg = k_egg, prob_annual = prob_annual, dt = dt, warm_only = warm_only,
      has_stage_field = has_stage_field, incubation_months = incubation_months
    ),
    requires = req,
    writes = c("globals.catastrophe_event", "population.alive"),
    description = "Apply decoupled exogenous CRN catastrophe flag and competing-risks hazard mortality.",
    role = "environment"
  )
}
