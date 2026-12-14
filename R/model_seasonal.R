# Seasonal mechanistic Maugean skate PVA prototype (dt = 1/12 yr monthly steps
# partitioned into Austral Warm Nov-Apr and Cool May-Oct, with explicit dated,
# immobile, depth-assigned egg capsules via OpenPVA::pva_process()).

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
      OpenPVA::pva_result(state)
    },
    params = list(),
    writes = c(
      "globals.month_in_year", "globals.season",
      "globals.do_shallow", "globals.do_mid", "globals.do_deep"
    ),
    description = "Advance Austral Warm/Cool calendar and zone-depth DO state.",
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

      # Clear post-release penalty flag after 12 months at liberty
      rel <- pop$released_new & (age_mo >= 24L)
      if (any(rel)) {
        state$population$released_new[rel] <- FALSE
      }

      # Irreversible maturation at birthday month boundaries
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
    params = list(h_f = h_f, h_m = h_m),
    requires = c(
      "population.age_months", "population.age", "population.mature",
      "population.sex", "population.released_new"
    ),
    writes = c("population.age_months", "population.age", "population.mature", "population.released_new"),
    description = "Advance monthly age and apply irreversible birthday maturation hazards.",
    role = "demography"
  )
}

.make_capsule_hatch_process <- function() {
  OpenPVA::pva_process(
    name = "capsule_incubation_hatch",
    run = function(state, context, params) {
      caps <- state$globals$capsules
      n_caps <- length(caps$elapsed_months)
      if (!n_caps) {
        state$globals$n_capsules <- 0L
        return(OpenPVA::pva_result(state))
      }

      inc_mo <- as.integer(params$incubation_months)
      if (inc_mo <= 0L) {
        state$globals$n_capsules <- as.integer(n_caps)
        return(OpenPVA::pva_result(state))
      }

      p_step <- params$H^(1 / inc_mo)
      if (isTRUE(state$globals$catastrophe_event)) {
        # Apply full acute catastrophe egg factor once during incubation month 0
        new_mask <- caps$elapsed_months == 0L
        if (any(new_mask)) {
          cat_mult <- (1 - params$catastrophe_adult_mort)^params$catastrophe_egg_mort_mult
          p_vec <- ifelse(new_mask, p_step * cat_mult, p_step)
        } else {
          p_vec <- rep(p_step, n_caps)
        }
      } else {
        p_vec <- rep(p_step, n_caps)
      }

      surv <- stats::runif(n_caps) < p_vec
      if (!any(surv)) {
        state$globals$capsules <- list(
          dam_id = integer(), patch_id = character(),
          depth_stratum = character(), elapsed_months = integer(), lay_time = integer()
        )
        state$globals$n_capsules <- 0L
        return(OpenPVA::pva_result(state))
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
      state$globals$n_capsules <- as.integer(length(stay_idx))

      n_hatch <- length(hatch_idx)
      if (!n_hatch) {
        return(OpenPVA::pva_result(state))
      }

      sex_new <- ifelse(stats::runif(n_hatch) < params$female_prob, "F", "M")
      state <- OpenPVA::add_individuals(
        state,
        sex = sex_new,
        age = rep(0L, n_hatch),
        age_months = rep(0L, n_hatch),
        patch_id = caps$patch_id[hatch_idx],
        mature = rep(FALSE, n_hatch),
        released_new = rep(FALSE, n_hatch),
        wildborn = rep(TRUE, n_hatch)
      )
      OpenPVA::pva_result(
        state,
        events = OpenPVA::pva_events("birth", n_hatch, "capsule_hatch")
      )
    },
    params = list(),
    requires = c("globals.capsules", "globals.catastrophe_event"),
    writes = c("globals.capsules", "globals.n_capsules"),
    creates = c("sex", "age", "age_months", "patch_id", "mature", "released_new", "wildborn"),
    description = "Incubate dated zone-depth egg capsules independently of mothers and hatch neonates.",
    role = "demography"
  )
}

.make_oviposition_process <- function() {
  OpenPVA::pva_process(
    name = "oviposition",
    run = function(state, context, params) {
      pop <- state$population
      eligible <- (pop$sex == "F") & pop$mature & (pop$age_months > 0L)
      if (params$laying_mode == "birthday") {
        eligible <- eligible & ((pop$age_months %% 12L) == 0L)
      }
      rows <- which(eligible)
      if (!length(rows)) {
        state$globals$n_capsules <- as.integer(length(state$globals$capsules$elapsed_months))
        return(OpenPVA::pva_result(state))
      }

      if (params$laying_mode == "birthday") {
        breed <- rows[stats::runif(length(rows)) < params$b]
        if (!length(breed)) {
          state$globals$n_capsules <- as.integer(length(state$globals$capsules$elapsed_months))
          return(OpenPVA::pva_result(state))
        }
        eggs_per_dam <- stats::rpois(length(breed), params$E)
      } else {
        breed <- rows
        eggs_per_dam <- stats::rpois(length(breed), params$b * params$E / 12.0)
      }

      keep <- eggs_per_dam > 0L
      if (!any(keep)) {
        state$globals$n_capsules <- as.integer(length(state$globals$capsules$elapsed_months))
        return(OpenPVA::pva_result(state))
      }
      breed <- breed[keep]
      eggs_per_dam <- eggs_per_dam[keep]
      n_eggs <- sum(eggs_per_dam)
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
        n_hatch <- sum(surv)
        state$globals$n_capsules <- 0L
        if (!n_hatch) return(OpenPVA::pva_result(state))
        sex_new <- ifelse(stats::runif(n_hatch) < params$female_prob, "F", "M")
        state <- OpenPVA::add_individuals(
          state,
          sex = sex_new,
          age = rep(0L, n_hatch),
          age_months = rep(0L, n_hatch),
          patch_id = patch_rep[surv],
          mature = rep(FALSE, n_hatch),
          released_new = rep(FALSE, n_hatch),
          wildborn = rep(TRUE, n_hatch)
        )
        return(OpenPVA::pva_result(
          state,
          events = OpenPVA::pva_events("birth", n_hatch, "immediate_hatch")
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
      state$globals$n_capsules <- as.integer(length(caps$elapsed_months))

      OpenPVA::pva_result(
        state,
        events = OpenPVA::pva_events("capsule_laid", n_eggs, "oviposition")
      )
    },
    params = list(),
    requires = c(
      "population.id", "population.sex", "population.mature",
      "population.age_months", "population.patch_id",
      "globals.capsules", "globals.catastrophe_event"
    ),
    writes = c("globals.capsules", "globals.n_capsules"),
    creates = c("sex", "age", "age_months", "patch_id", "mature", "released_new", "wildborn"),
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
    dam_removal_month = NA_integer_,
    name = "maugean_skate_seasonal") {
  laying_mode <- match.arg(laying_mode)
  incubation_months <- as.integer(incubation_months)
  n_steps <- as.integer(12L * as.integer(n_years))

  if (is.null(schedule)) {
    schedule <- build_life_schedule(bundle$rates_table, max_age = bundle$params$max_age)
  }
  empty_capsules <- list(
    dam_id = integer(),
    patch_id = character(),
    depth_stratum = character(),
    elapsed_months = integer(),
    lay_time = integer()
  )
  if (is.null(init_pop)) {
    init_st <- build_seasonal_initial_state(
      n0 = bundle$params$n0_2014_free_swimming,
      schedule = schedule,
      incubation_months = incubation_months,
      shares = c(
        MH_TableHead = bundle$params$init_share_tablehead,
        MH_SwanBasin = bundle$params$init_share_swanbasin,
        MH_WHA = bundle$params$init_share_wha
      ),
      female_prob = bundle$params$offspring_female_prob,
      deep_share = bundle$params$egg_depth_deep_share
    )
    init_pop <- init_st$population
    if (is.null(init_capsules)) init_capsules <- init_st$capsules
  } else if (is.null(init_capsules)) {
    init_capsules <- empty_capsules
  }

  p <- bundle$params
  p$max_age <- schedule$params$max_age
  p$b <- schedule$params$b
  p$E <- schedule$params$E
  p$H <- schedule$params$H
  p$female_prob <- schedule$params$female_prob
  p$incubation_months <- incubation_months
  p$laying_mode <- laying_mode
  p$enable_catastrophe <- isTRUE(enable_catastrophe)
  p$enable_dispersal <- isTRUE(enable_dispersal)
  p$enable_survey <- isTRUE(enable_survey)
  p$dam_removal_month <- if (is.na(dam_removal_month)) -1L else as.integer(dam_removal_month)
  p$enable_dam_removal <- !is.na(dam_removal_month)
  p$survey_q <- 0.05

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

  env_proc <- .make_seasonal_env_process()
  age_mat_proc <- .make_monthly_age_mature_process(schedule)
  hatch_proc <- .make_capsule_hatch_process()
  ovi_proc <- .make_oviposition_process()

  # Bind active scalar params safely via factory functions
  env_factory <- function(params) {
    proc <- env_proc
    proc$params <- list(do_baseline_pre2009_pct = params$do_baseline_pre2009_pct)
    proc
  }
  hatch_factory <- function(params) {
    proc <- hatch_proc
    proc$params <- list(
      incubation_months = params$incubation_months,
      H = params$H,
      female_prob = params$female_prob,
      catastrophe_adult_mort = params$catastrophe_adult_mort,
      catastrophe_egg_mort_mult = params$catastrophe_egg_mort_mult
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
      catastrophe_egg_mort_mult = params$catastrophe_egg_mort_mult
    )
    proc
  }

  OpenPVA::pva_model(
    params = p,
    rates = schedule$rates,
    init = init_pop,
    n_steps = n_steps,
    fields = list(
      patch_id = "MH_TableHead",
      mature = FALSE,
      released_new = FALSE,
      wildborn = TRUE,
      age_months = 0L
    ),
    globals = list(
      catastrophe_event = FALSE,
      month_in_year = 1L,
      season = "warm",
      do_shallow = p$do_baseline_pre2009_pct,
      do_mid = p$do_baseline_pre2009_pct,
      do_deep = p$do_baseline_pre2009_pct,
      capsules = init_capsules,
      n_capsules = as.integer(length(init_capsules$elapsed_months))
    ),
    name = name,
    dt = 1 / 12,
    pedigree = FALSE,
    initial_census = TRUE
  ) |>
    OpenPVA::step_process(
      env_factory,
      uses = "do_baseline_pre2009_pct"
    ) |>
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
    ) |>
    OpenPVA::step_survival(
      name = "monthly_survival",
      probability = ~ ifelse(
        age >= max_age,
        0,
        rate("p_surv")^(1 / 12) * ifelse(released_new, captive_post_release_surv_mult^(1 / 12), 1.0)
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
        "catastrophe_adult_mort", "catastrophe_egg_mort_mult"
      )
    ) |>
    OpenPVA::step_process(
      ovi_factory,
      uses = c(
        "laying_mode", "b", "E", "H", "female_prob", "incubation_months",
        "egg_depth_deep_share", "catastrophe_adult_mort", "catastrophe_egg_mort_mult"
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
        pmax(0, survey_q * plogis(cpue_selectivity_slope * (rate("tl_mm_vbgf") - cpue_selectivity_l50_mm)))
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
