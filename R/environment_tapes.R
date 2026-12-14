# Shared pre-generated exogenous environmental & catastrophe CRN tapes
# cleanly decoupling climate/hydrology/catastrophe draws from demographic RNG.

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

.ar1_matrix <- function(n_runs, n_steps, phi_step, sd_step) {
  innov_sd <- sd_step * sqrt(max(0, 1 - phi_step^2))
  mat <- matrix(0, nrow = n_runs, ncol = n_steps)
  if (n_runs == 0L || n_steps == 0L) return(mat)
  cur <- stats::rnorm(n_runs, mean = 0, sd = sd_step)
  mat[, 1L] <- cur
  if (n_steps > 1L) {
    for (t in 2:n_steps) {
      cur <- phi_step * cur + stats::rnorm(n_runs, mean = 0, sd = innov_sd)
      mat[, t] <- cur
    }
  }
  mat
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

  .with_isolated_rng(seed, {
    phi_dt <- params$do_ar1_phi^dt
    z_basin <- .ar1_matrix(n_runs, n_steps, phi_dt, sd_step = 1.0)
    z_inflow <- .ar1_matrix(n_runs, n_steps, phi_dt, sd_step = 1.0)
    u_cat <- matrix(stats::runif(n_runs * n_steps), nrow = n_runs, ncol = n_steps)
    u_out <- matrix(stats::runif(n_runs * n_steps), nrow = n_runs, ncol = n_steps)

    # Seasonal + stochastic Gordon/King river flow (m3/s) & halocline (m)
    q_mean <- params$river_flow_mean_m3s
    if (climate_regime == "adverse_wet") {
      q_mean <- q_mean * 1.25
    }
    step_idx <- seq.int(0L, n_steps - 1L)
    if (dt < 1) {
      mo <- (step_idx %% 12L) + 1L
      # Austral wet-winter / drier-summer seasonality around Nov=1
      seas_flow <- ifelse(mo >= 5L & mo <= 10L, 1.15, 0.85)
      seas_temp <- ifelse(mo <= 6L, 1.5, -1.5)
    } else {
      seas_flow <- rep(1.0, n_steps)
      seas_temp <- rep(0.0, n_steps)
    }

    flow_mat <- matrix(0, nrow = n_runs, ncol = n_steps)
    halo_mat <- matrix(0, nrow = n_runs, ncol = n_steps)
    temp_mat <- matrix(0, nrow = n_runs, ncol = n_steps)
    trend_rate <- params$warming_trend_c_per_decade / 10.0

    for (j in seq_len(n_steps)) {
      yr <- step_idx[j] * dt
      flow_j <- pmax(80, q_mean * seas_flow[j] * exp(0.28 * z_inflow[, j]))
      flow_mat[, j] <- flow_j
      # Deeper halocline under higher freshwater inflow (>6 m blocks recharge when >200 m3/s)
      halo_mat[, j] <- pmax(2.5, pmin(11.0, 5.2 + 0.012 * (flow_j - 200)))
      temp_mat[, j] <- 15.0 + seas_temp[j] + trend_rate * yr + 0.35 * z_basin[, j]
    }

    list(
      n_runs = n_runs,
      n_steps = n_steps,
      dt = dt,
      seed = as.integer(seed),
      climate_regime = climate_regime,
      z_basin = z_basin,
      z_inflow = z_inflow,
      u_catastrophe = u_cat,
      u_outage = u_out,
      river_flow_m3s = flow_mat,
      halocline_m = halo_mat,
      temp_c = temp_mat
    )
  })
}

make_tape_environment_process <- function(
    tape,
    params,
    dt = 1,
    phys_model = NULL,
    demand_system = c("imas_epa", "wallis_lower"),
    action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0)) {
  demand_system <- match.arg(demand_system)
  writes <- c(
    "globals.month_in_year", "globals.season",
    "globals.do_shallow", "globals.do_mid", "globals.do_deep",
    "globals.egg_surv_month_deep", "globals.egg_surv_month_shallow"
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
        return(OpenPVA::pva_result(state))
      }

      prev_phys <- state$globals$phys_state
      if (is.null(prev_phys)) {
        prev_phys <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0)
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
      state$globals$egg_surv_month_deep <- NULL
      state$globals$egg_surv_month_shallow <- NULL
      OpenPVA::pva_result(state)
    },
    params = list(
      tape = tape, params = params, dt = dt,
      phys_model = phys_model, demand_system = demand_system, action = action
    ),
    writes = writes,
    description = "Replay decoupled exogenous environmental/hydrology CRN tape and optional O1-O4 physics.",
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
