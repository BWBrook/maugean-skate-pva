# Seasonal mechanistic Maugean skate PVA prototype (dt = 1/12 yr monthly steps
# partitioned into Austral Warm Nov-Apr and Cool May-Oct, with explicit dated,
# immobile, depth-assigned egg capsules via OpenPVA::pva_process()).
# V0.1 fixes:
# - Resolves parameters/overrides BEFORE derived objects (zero silent J compensation)
# - Exposes ALL currently incubating capsules across elapsed_months 0..(inc_mo-1)
# - Supports zone x depth egg DO exposure and optional shared exogenous tapes
# - Emits independent capsule conservation events verified by verify_capsule_accounting()

.make_seasonal_env_process <- function() {
  OpenPVA::pva_process(
    name = "seasonal_environment",
    run = function(state, context, params) {
      month_in_year <- as.integer(context$time %% 12L) + 1L
      season <- if (month_in_year <= 6L) "warm" else "cool"
      do_base <- params$do_baseline_pre2009_pct
      state$globals$month_in_year <- month_in_year
      state$globals$season <- season
      state$globals$do_shallow <- do_base
      state$globals$do_mid <- do_base
      state$globals$do_deep <- do_base
      state$globals$egg_surv_month_deep <- NULL
      state$globals$egg_surv_month_shallow <- NULL
      OpenPVA::pva_result(state)
    },
    params = list(),
    writes = c(
      "globals.month_in_year", "globals.season",
      "globals.do_shallow", "globals.do_mid", "globals.do_deep",
      "globals.egg_surv_month_deep", "globals.egg_surv_month_shallow"
    ),
    description = "Advance Austral Warm/Cool calendar and benign zone-depth DO state.",
    role = "environment"
  )
}

.make_monthly_age_mature_process <- function(schedule) {
  h_f <- schedule$female$p_mature_hazard
  h_m <- schedule$male$p_mature_hazard
  OpenPVA::pva_process(
    name = "monthly_age_maturation",
    run = function(state, context, params) {
      pop <- state$population
      age_mo <- pop$age_months + 1L
      age_yr <- as.integer(age_mo %/% 12L)
      state$population$age_months <- age_mo
      state$population$age <- age_yr
      state$population$tl_mm <- .compute_monthly_tl_vec(pop$sex, age_mo, params$schedule)

      rel <- pop$released_new & (age_mo >= 24L)
      if (any(rel)) {
        state$population$released_new[rel] <- FALSE
      }

      bday_immature <- (!pop$mature) & ((age_mo %% 12L) == 0L)
      if (any(bday_immature)) {
        idx <- which(bday_immature)
        is_f <- pop$sex[idx] == "F"
        a_clamped <- pmin(age_yr[idx] + 1L, length(params$h_f))
        probs <- ifelse(is_f, params$h_f[a_clamped], params$h_m[a_clamped])
        matured <- idx[stats::runif(length(idx)) < probs]
        if (length(matured)) {
          state$population$mature[matured] <- TRUE
        }
      }
      OpenPVA::pva_result(state)
    },
    params = list(h_f = h_f, h_m = h_m, schedule = schedule),
    requires = c(
      "population.age_months", "population.age", "population.tl_mm",
      "population.mature", "population.sex", "population.released_new"
    ),
    writes = c("population.age_months", "population.age", "population.tl_mm", "population.mature", "population.released_new"),
    description = "Advance monthly age, piecewise-linear VBGF length tl_mm, and irreversible maturation hazards.",
    role = "demography"
  )
}

.make_capsule_hatch_process <- function() {
  OpenPVA::pva_process(
    name = "capsule_incubation_hatch",
    run = function(state, context, params) {
      caps <- state$globals$capsules
      n_before <- as.integer(length(caps$elapsed_months))

      if (!n_before) {
        state$globals$n_capsules <- 0L
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("capsule_before_hatch", "capsule_died", "capsule_hatched", "capsule_after_hatch"),
            c(0L, 0L, 0L, 0L),
            "capsule_hatch"
          )
        ))
      }

      inc_mo <- as.integer(params$incubation_months)
      if (inc_mo <= 0L) {
        state$globals$n_capsules <- n_before
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("capsule_before_hatch", "capsule_died", "capsule_hatched", "capsule_after_hatch"),
            c(n_before, 0L, 0L, n_before),
            "capsule_hatch"
          )
        ))
      }

      p_base <- params$H^(1 / inc_mo)
      # Depth-stratum & zone monthly survival multiplier when harbour physics is active
      s_deep <- state$globals$egg_surv_month_deep
      s_shal <- state$globals$egg_surv_month_shallow
      if (!is.null(s_deep) && !is.null(s_shal)) {
        is_deep <- caps$depth_stratum == ">15m"
        if (is.null(names(s_deep))) {
          mult_do <- ifelse(is_deep, s_deep, s_shal)
        } else {
          mult_do <- ifelse(
            is_deep,
            unname(s_deep[caps$patch_id]),
            unname(s_shal[caps$patch_id])
          )
        }
        p_vec <- p_base * mult_do
      } else {
        p_vec <- rep(p_base, n_before)
      }

      # V0.1 fix: acute catastrophe hits ALL currently incubating capsules (all elapsed_months)
      if (isTRUE(state$globals$catastrophe_event)) {
        cat_mult <- (1 - params$catastrophe_adult_mort)^params$catastrophe_egg_mort_mult
        p_vec <- p_vec * cat_mult
      }

      # Optional test injection: allow deliberate deletion verification in T14
      if (!is.null(params$debug_drop_n) && params$debug_drop_n > 0L &&
          context$time == params$debug_drop_time) {
        drop_k <- min(as.integer(params$debug_drop_n), length(caps$elapsed_months))
        keep_idx <- seq.int(drop_k + 1L, length(caps$elapsed_months))
        caps <- lapply(caps, function(v) v[keep_idx])
      }

      n_working <- length(caps$elapsed_months)
      surv <- stats::runif(n_working) < p_vec[seq_len(n_working)]
      n_died <- as.integer(sum(!surv))

      if (!any(surv)) {
        state$globals$capsules <- list(
          dam_id = integer(), patch_id = character(),
          depth_stratum = character(), elapsed_months = integer(), lay_time = integer()
        )
        state$globals$n_capsules <- 0L
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("capsule_before_hatch", "capsule_died", "capsule_hatched", "capsule_after_hatch"),
            c(n_before, n_died, 0L, 0L),
            "capsule_hatch"
          )
        ))
      }

      elapsed_next <- caps$elapsed_months[surv] + 1L
      hatch_mask <- elapsed_next >= inc_mo
      stay_mask <- !hatch_mask

      surv_idx <- which(surv)
      stay_idx <- surv_idx[stay_mask]
      hatch_idx <- surv_idx[hatch_mask]

      state$globals$capsules <- list(
        dam_id = caps$dam_id[stay_idx],
        patch_id = caps$patch_id[stay_idx],
        depth_stratum = caps$depth_stratum[stay_idx],
        elapsed_months = elapsed_next[stay_mask],
        lay_time = caps$lay_time[stay_idx]
      )
      n_after <- as.integer(length(stay_idx))
      state$globals$n_capsules <- n_after

      n_hatch <- as.integer(length(hatch_idx))
      if (!n_hatch) {
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("capsule_before_hatch", "capsule_died", "capsule_hatched", "capsule_after_hatch"),
            c(n_before, n_died, 0L, n_after),
            "capsule_hatch"
          )
        ))
      }

      sex_new <- ifelse(stats::runif(n_hatch) < params$female_prob, "F", "M")
      tl_new <- ifelse(sex_new == "F", params$tl_0_f, params$tl_0_m)
      state <- OpenPVA::add_individuals(
        state,
        sex = sex_new,
        age = rep(0L, n_hatch),
        age_months = rep(0L, n_hatch),
        tl_mm = tl_new,
        patch_id = caps$patch_id[hatch_idx],
        mature = rep(FALSE, n_hatch),
        released_new = rep(FALSE, n_hatch),
        wildborn = rep(TRUE, n_hatch)
      )
      OpenPVA::pva_result(
        state,
        events = OpenPVA::pva_events(
          c("birth", "capsule_before_hatch", "capsule_died", "capsule_hatched", "capsule_after_hatch"),
          c(n_hatch, n_before, n_died, n_hatch, n_after),
          "capsule_hatch"
        )
      )
    },
    params = list(),
    requires = c(
      "globals.capsules", "globals.catastrophe_event",
      "globals.egg_surv_month_deep", "globals.egg_surv_month_shallow"
    ),
    writes = c("globals.capsules", "globals.n_capsules"),
    creates = c("sex", "age", "age_months", "tl_mm", "patch_id", "mature", "released_new", "wildborn"),
    description = "Incubate dated zone-depth egg capsules across all elapsed ages independently of mothers and hatch neonates.",
    role = "demography"
  )
}

.make_oviposition_process <- function() {
  OpenPVA::pva_process(
    name = "oviposition",
    run = function(state, context, params) {
      pop <- state$population
      n_before <- as.integer(length(state$globals$capsules$elapsed_months))
      eligible <- (pop$sex == "F") & pop$mature & (pop$age_months > 0L)
      if (params$laying_mode == "birthday") {
        eligible <- eligible & ((pop$age_months %% 12L) == 0L)
      }
      rows <- which(eligible)
      if (!length(rows)) {
        state$globals$n_capsules <- n_before
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("capsule_before_ovi", "capsule_laid", "capsule_after_ovi"),
            c(n_before, 0L, n_before),
            "oviposition"
          )
        ))
      }

      if (params$laying_mode == "birthday") {
        breed <- rows[stats::runif(length(rows)) < params$b]
        if (!length(breed)) {
          state$globals$n_capsules <- n_before
          return(OpenPVA::pva_result(
            state,
            events = OpenPVA::pva_events(
              c("capsule_before_ovi", "capsule_laid", "capsule_after_ovi"),
              c(n_before, 0L, n_before),
              "oviposition"
            )
          ))
        }
        eggs_per_dam <- stats::rpois(length(breed), params$E)
      } else {
        breed <- rows
        eggs_per_dam <- stats::rpois(length(breed), params$b * params$E / 12.0)
      }

      keep <- eggs_per_dam > 0L
      if (!any(keep)) {
        state$globals$n_capsules <- n_before
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("capsule_before_ovi", "capsule_laid", "capsule_after_ovi"),
            c(n_before, 0L, n_before),
            "oviposition"
          )
        ))
      }
      breed <- breed[keep]
      eggs_per_dam <- eggs_per_dam[keep]
      n_eggs <- as.integer(sum(eggs_per_dam))
      dam_rep <- rep(pop$id[breed], eggs_per_dam)
      patch_rep <- rep(pop$patch_id[breed], eggs_per_dam)

      if (as.integer(params$incubation_months) == 0L) {
        cat_mult <- if (isTRUE(state$globals$catastrophe_event)) {
          (1 - params$catastrophe_adult_mort)^params$catastrophe_egg_mort_mult
        } else {
          1.0
        }
        surv_p <- params$H * cat_mult
        surv <- stats::runif(n_eggs) < surv_p
        n_hatch <- as.integer(sum(surv))
        state$globals$n_capsules <- 0L
        if (!n_hatch) {
          return(OpenPVA::pva_result(
            state,
            events = OpenPVA::pva_events(
              c("capsule_before_ovi", "capsule_laid", "capsule_after_ovi"),
              c(0L, 0L, 0L),
              "oviposition"
            )
          ))
        }
        sex_new <- ifelse(stats::runif(n_hatch) < params$female_prob, "F", "M")
        tl_new <- ifelse(sex_new == "F", params$tl_0_f, params$tl_0_m)
        state <- OpenPVA::add_individuals(
          state,
          sex = sex_new,
          age = rep(0L, n_hatch),
          age_months = rep(0L, n_hatch),
          tl_mm = tl_new,
          patch_id = patch_rep[surv],
          mature = rep(FALSE, n_hatch),
          released_new = rep(FALSE, n_hatch),
          wildborn = rep(TRUE, n_hatch)
        )
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events(
            c("birth", "capsule_before_ovi", "capsule_laid", "capsule_after_ovi"),
            c(n_hatch, 0L, 0L, 0L),
            "oviposition"
          )
        ))
      }

      depth_draw <- ifelse(stats::runif(n_eggs) < params$egg_depth_deep_share, ">15m", "0-15m")
      caps <- state$globals$capsules
      caps$dam_id <- c(caps$dam_id, as.integer(dam_rep))
      caps$patch_id <- c(caps$patch_id, as.character(patch_rep))
      caps$depth_stratum <- c(caps$depth_stratum, depth_draw)
      caps$elapsed_months <- c(caps$elapsed_months, rep(0L, n_eggs))
      caps$lay_time <- c(caps$lay_time, rep(as.integer(context$time), n_eggs))
      state$globals$capsules <- caps
      n_after <- as.integer(length(caps$elapsed_months))
      state$globals$n_capsules <- n_after

      OpenPVA::pva_result(
        state,
        events = OpenPVA::pva_events(
          c("capsule_before_ovi", "capsule_laid", "capsule_after_ovi"),
          c(n_before, n_eggs, n_after),
          "oviposition"
        )
      )
    },
    params = list(),
    requires = c(
      "population.id", "population.sex", "population.mature",
      "population.age_months", "population.patch_id",
      "globals.capsules", "globals.catastrophe_event"
    ),
    writes = c("globals.capsules", "globals.n_capsules"),
    creates = c("sex", "age", "age_months", "tl_mm", "patch_id", "mature", "released_new", "wildborn"),
    description = "Lay dated egg capsules into zone-depth strata (or hatch immediately if incubation_months == 0).",
    role = "demography"
  )
}

build_seasonal_model <- function(
    bundle,
    schedule = NULL,
    n_years = 10L,
    init_pop = NULL,
    init_capsules = NULL,
    incubation_months = 7L,
    laying_mode = c("birthday", "uniform_monthly"),
    enable_catastrophe = FALSE,
    enable_dispersal = TRUE,
    enable_survey = TRUE,
    catastrophe_annual_prob = NULL,
    catastrophe_adult_mort = NULL,
    survey_q = 0.05,
    dam_removal_month = NA_integer_,
    env_tape = NULL,
    phys_model = NULL,
    demand_system = c("imas_epa", "wallis_lower"),
    action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0),
    do_response_mode = c("logistic", "deficit_hazard"),
    acute_hypoxia_mode = c("unresolved_catastrophe", "resolved_do_extremes"),
    debug_drop_n = 0L,
    debug_drop_time = -1L,
    overrides = list(),
    name = "maugean_skate_seasonal") {
  laying_mode <- match.arg(laying_mode)
  demand_system <- match.arg(demand_system)
  do_response_mode <- match.arg(do_response_mode)
  acute_hypoxia_mode <- match.arg(acute_hypoxia_mode)
  incubation_months <- as.integer(incubation_months)
  n_steps <- as.integer(12L * as.integer(n_years))

  explicit <- list(
    incubation_months = incubation_months,
    laying_mode = laying_mode,
    enable_catastrophe = isTRUE(enable_catastrophe),
    enable_dispersal = isTRUE(enable_dispersal),
    enable_survey = isTRUE(enable_survey),
    catastrophe_annual_prob = if (!is.null(catastrophe_annual_prob)) as.numeric(catastrophe_annual_prob) else NULL,
    catastrophe_adult_mort = if (!is.null(catastrophe_adult_mort)) as.numeric(catastrophe_adult_mort) else NULL,
    dam_removal_month = if (is.na(dam_removal_month)) -1L else as.integer(dam_removal_month),
    enable_dam_removal = !is.na(dam_removal_month),
    survey_q = as.numeric(survey_q)
  )

  # V0.1 fix: resolve overrides & params BEFORE building schedule, dispersal, or initial state
  p <- resolve_param_list(bundle, overrides = overrides, explicit = explicit)

  if (isTRUE(p$enable_catastrophe) && acute_hypoxia_mode == "resolved_do_extremes" &&
      isTRUE(p$catastrophe_annual_prob > 0)) {
    stop(
      "Cannot combine unresolved catastrophe mortality with resolved_do_extremes; ",
      "set catastrophe_annual_prob = 0 or acute_hypoxia_mode = 'unresolved_catastrophe'",
      call. = FALSE
    )
  }

  if (!is.null(schedule)) {
    if (!"max_age" %in% names(overrides)) p$max_age <- schedule$params$max_age
    if (!"breeding_prob_baseline" %in% names(overrides)) p$breeding_prob_baseline <- schedule$params$b
    if (!"wild_eggs_per_mature_female" %in% names(overrides)) p$wild_eggs_per_mature_female <- schedule$params$E
    if (!"egg_hatch_surv_benign" %in% names(overrides)) p$egg_hatch_surv_benign <- schedule$params$H
    if (!"offspring_female_prob" %in% names(overrides)) p$offspring_female_prob <- schedule$params$female_prob
  }

  p$max_age <- as.integer(p$max_age)
  schedule <- .sync_schedule_with_params(bundle, schedule = schedule, p = p, overrides = overrides)
  p$b <- as.numeric(p$breeding_prob_baseline)
  p$E <- as.numeric(p$wild_eggs_per_mature_female)
  p$H <- as.numeric(p$egg_hatch_surv_benign)
  p$female_prob <- as.numeric(p$offspring_female_prob)
  p$debug_drop_n <- as.integer(debug_drop_n)
  p$debug_drop_time <- as.integer(debug_drop_time)

  p$dispersal_matrix_month <- build_gravity_dispersal(
    shares = c(
      MH_TableHead = p$init_share_tablehead,
      MH_SwanBasin = p$init_share_swanbasin,
      MH_WHA = p$init_share_wha
    ),
    mean_departure = p$disp_mh_annual,
    dt = 1 / 12,
    include_bathurst = TRUE
  )

  empty_capsules <- list(
    dam_id = integer(),
    patch_id = character(),
    depth_stratum = character(),
    elapsed_months = integer(),
    lay_time = integer()
  )
  if (is.null(init_pop)) {
    init_st <- build_seasonal_initial_state(
      n0 = p$n0_2014_free_swimming,
      schedule = schedule,
      incubation_months = incubation_months,
      shares = c(
        MH_TableHead = p$init_share_tablehead,
        MH_SwanBasin = p$init_share_swanbasin,
        MH_WHA = p$init_share_wha
      ),
      female_prob = p$female_prob,
      deep_share = p$egg_depth_deep_share
    )
    init_pop <- init_st$population
    if (is.null(init_capsules)) init_capsules <- init_st$capsules
  } else {
    if (is.null(init_pop$tl_mm)) {
      init_pop$tl_mm <- .compute_monthly_tl_vec(init_pop$sex, init_pop$age_months %||% (init_pop$age * 12L), schedule)
    }
    if (is.null(init_capsules)) init_capsules <- empty_capsules
  }

  p$tl_0_f <- as.numeric(schedule$female$tl_mm_vbgf[[1L]])
  p$tl_0_m <- as.numeric(schedule$male$tl_mm_vbgf[[1L]])

  env_proc <- if (!is.null(env_tape)) {
    make_tape_environment_process(
      env_tape, params = p, dt = 1 / 12,
      phys_model = phys_model, demand_system = demand_system, action = action,
      incubation_months = incubation_months, do_response_mode = do_response_mode
    )
  } else {
    .make_seasonal_env_process()
  }
  age_mat_proc <- .make_monthly_age_mature_process(schedule)
  hatch_proc <- .make_capsule_hatch_process()
  ovi_proc <- .make_oviposition_process()

  env_factory <- function(params) {
    proc <- env_proc
    if (is.null(env_tape)) {
      proc$params <- list(do_baseline_pre2009_pct = params$do_baseline_pre2009_pct)
    }
    proc
  }
  hatch_factory <- function(params) {
    proc <- hatch_proc
    proc$params <- list(
      incubation_months = params$incubation_months,
      H = params$H,
      female_prob = params$female_prob,
      catastrophe_adult_mort = params$catastrophe_adult_mort,
      catastrophe_egg_mort_mult = params$catastrophe_egg_mort_mult,
      tl_0_f = params$tl_0_f,
      tl_0_m = params$tl_0_m,
      debug_drop_n = params$debug_drop_n,
      debug_drop_time = params$debug_drop_time
    )
    proc
  }
  ovi_factory <- function(params) {
    proc <- ovi_proc
    proc$params <- list(
      laying_mode = params$laying_mode,
      b = params$b,
      E = params$E,
      H = params$H,
      female_prob = params$female_prob,
      incubation_months = params$incubation_months,
      egg_depth_deep_share = params$egg_depth_deep_share,
      catastrophe_adult_mort = params$catastrophe_adult_mort,
      catastrophe_egg_mort_mult = params$catastrophe_egg_mort_mult,
      tl_0_f = params$tl_0_f,
      tl_0_m = params$tl_0_m
    )
    proc
  }

  mod <- OpenPVA::pva_model(
    params = p,
    rates = schedule$rates,
    init = init_pop,
    n_steps = n_steps,
    fields = list(
      patch_id = "MH_TableHead",
      mature = FALSE,
      released_new = FALSE,
      wildborn = TRUE,
      age_months = 0L,
      tl_mm = as.numeric(schedule$female$tl_mm_vbgf[[1L]])
    ),
    globals = c(
      list(
        catastrophe_event = FALSE,
        month_in_year = 1L,
        season = "warm",
        do_shallow = p$do_baseline_pre2009_pct,
        do_mid = p$do_baseline_pre2009_pct,
        do_deep = p$do_baseline_pre2009_pct,
        egg_surv_month_deep = NULL,
        egg_surv_month_shallow = NULL,
        capsules = init_capsules,
        n_capsules = as.integer(length(init_capsules$elapsed_months))
      ),
      .default_do_globals()
    ),
    name = name,
    dt = 1 / 12,
    pedigree = FALSE,
    initial_census = TRUE
  ) |>
    OpenPVA::step_process(
      env_factory,
      uses = if (is.null(env_tape)) "do_baseline_pre2009_pct" else character()
    )

  if (!is.null(env_tape) && isTRUE(p$enable_catastrophe)) {
    mod <- mod |>
      OpenPVA::step_process(
        make_tape_catastrophe_process(
          env_tape,
          p_adult_excess = p$catastrophe_adult_mort,
          k_juv = p$catastrophe_juv_mort_mult,
          k_egg = p$catastrophe_egg_mort_mult,
          prob_annual = p$catastrophe_annual_prob,
          dt = 1 / 12,
          warm_only = TRUE,
          acute_hypoxia_mode = acute_hypoxia_mode,
          has_stage_field = FALSE
        ),
        uses = character()
      )
  } else {
    mod <- mod |>
      OpenPVA::step_catastrophe(
        name = "warm_catastrophe",
        probability = ~ ifelse((time %% 12L) < 6L, 1 - (1 - catastrophe_annual_prob)^(1 / 6), 0),
        mortality = ~ ifelse(
          age < 4L,
          1 - (1 - catastrophe_adult_mort)^catastrophe_juv_mort_mult,
          catastrophe_adult_mort
        ),
        global = "catastrophe_event",
        enabled = ~enable_catastrophe
      )
  }

  mod |>
    OpenPVA::step_survival(
      name = "monthly_survival",
      probability = ~ ifelse(
        age >= max_age,
        0,
        rate("p_surv")^(1 / 12) *
          ifelse(released_new, captive_post_release_surv_mult^(1 / 12), 1.0) *
          ifelse(
            age < 4L,
            ifelse(patch_id == "MH_TableHead", juv_surv_th,
              ifelse(patch_id == "MH_SwanBasin", juv_surv_sb, ifelse(patch_id == "MH_WHA", juv_surv_wha, 1.0))),
            ifelse(patch_id == "MH_TableHead", adult_surv_th,
              ifelse(patch_id == "MH_SwanBasin", adult_surv_sb, ifelse(patch_id == "MH_WHA", adult_surv_wha, 1.0)))
          )
      )
    ) |>
    OpenPVA::step_dispersal(
      name = "monthly_dispersal",
      transition = ~dispersal_matrix_month,
      field = "patch_id",
      enabled = ~enable_dispersal
    ) |>
    OpenPVA::step_process(
      age_mat_proc,
      uses = character()
    ) |>
    OpenPVA::step_process(
      hatch_factory,
      uses = c(
        "incubation_months", "H", "female_prob",
        "catastrophe_adult_mort", "catastrophe_egg_mort_mult",
        "tl_0_f", "tl_0_m", "debug_drop_n", "debug_drop_time"
      )
    ) |>
    OpenPVA::step_process(
      ovi_factory,
      uses = c(
        "laying_mode", "b", "E", "H", "female_prob", "incubation_months",
        "egg_depth_deep_share", "catastrophe_adult_mort", "catastrophe_egg_mort_mult",
        "tl_0_f", "tl_0_m"
      )
    ) |>
    OpenPVA::step_remove(
      name = "experimental_dam_removal",
      probability = 1.0,
      eligible = ~ sex == "F" & mature,
      cause = "experimental_dam_removal",
      when = ~ time == dam_removal_month,
      enabled = ~enable_dam_removal
    ) |>
    OpenPVA::step_survey(
      name = "seasonal_gillnet_survey",
      field = "gillnet_catch",
      detection = ~ pmin(
        1,
        pmax(0, survey_q * plogis(cpue_selectivity_slope * (tl_mm - cpue_selectivity_l50_mm)))
      ),
      when = ~ (time %% 6L) == 5L,
      enabled = ~enable_survey
    ) |>
    OpenPVA::step_census(
      name = "monthly_census",
      metrics = list(
        n_alive = ~N,
        n_female = ~ sum(sex == "F"),
        n_male = ~ sum(sex == "M"),
        n_mature = ~ sum(mature),
        n_mature_f = ~ sum(sex == "F" & mature),
        n_age0 = ~ sum(age == 0L),
        n_capsules = ~n_capsules,
        n_tablehead = ~ sum(patch_id == "MH_TableHead"),
        n_swanbasin = ~ sum(patch_id == "MH_SwanBasin"),
        n_wha = ~ sum(patch_id == "MH_WHA"),
        n_bathurst = ~ sum(patch_id == "Bathurst")
      )
    )
}
