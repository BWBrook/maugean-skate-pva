# Native OpenPVA 2.4 monthly egg-stage seasonal prototype (dt = 1/12 yr).
# Represents eggs explicitly as living OpenPVA individuals with stage == "egg"
# and age in 0..(incubation_months - 1), transitioning natively via step_age()
# + step_assign() into stage == "free_swimming" while retaining mother_id,
# patch_id, pedigree_F, and native OpenPVA::summarise_accounting().
# Phase 3B.1 fixes:
# - Preserves maturity_col, longevity_mode, juv_alloc, match_productivity when syncing schedule
# - Wires zone x depth DO survival multipliers (both eggs & free-swimming) + hydro flow window

build_seasonal_native_model <- function(
    bundle,
    schedule = NULL,
    n_years = 10L,
    init_pop = NULL,
    incubation_months = 7L,
    enable_catastrophe = FALSE,
    enable_dispersal = TRUE,
    enable_survey = TRUE,
    pedigree = FALSE,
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
    overrides = list(),
    name = "maugean_skate_seasonal_native") {
  # Preserve the v2.4.0 acceptance run alongside the 2.4.1 role annotation.
  demographic_assignment <- if ("role" %in% names(formals(OpenPVA::step_assign))) {
    function(model, ...) OpenPVA::step_assign(model, ..., role = "demography")
  } else OpenPVA::step_assign
  demand_system <- match.arg(demand_system)
  do_response_mode <- match.arg(do_response_mode)
  acute_hypoxia_mode <- match.arg(acute_hypoxia_mode)
  incubation_months <- as.integer(incubation_months)
  n_steps <- as.integer(12L * as.integer(n_years))

  explicit <- list(
    incubation_months = incubation_months,
    enable_catastrophe = isTRUE(enable_catastrophe),
    enable_dispersal = isTRUE(enable_dispersal),
    enable_survey = isTRUE(enable_survey),
    catastrophe_annual_prob = if (!is.null(catastrophe_annual_prob)) as.numeric(catastrophe_annual_prob) else NULL,
    catastrophe_adult_mort = if (!is.null(catastrophe_adult_mort)) as.numeric(catastrophe_adult_mort) else NULL,
    dam_removal_month = if (is.na(dam_removal_month)) -1L else as.integer(dam_removal_month),
    enable_dam_removal = !is.na(dam_removal_month),
    survey_q = as.numeric(survey_q)
  )

  p <- resolve_param_list(bundle, overrides = overrides, explicit = explicit)

  if (isTRUE(p$enable_catastrophe) && acute_hypoxia_mode == "resolved_do_extremes" &&
      isTRUE(p$catastrophe_annual_prob > 0)) {
    stop(
      "Cannot combine unresolved catastrophe mortality with resolved_do_extremes",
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

  sched_eff <- .sync_schedule_with_params(bundle, schedule = schedule, p = p, overrides = overrides)

  mlt <- build_monthly_life_table(
    sched_eff,
    incubation_months = incubation_months,
    H_override = p$egg_hatch_surv_benign,
    b_override = p$breeding_prob_baseline,
    E_override = p$wild_eggs_per_mature_female,
    female_prob_override = p$offspring_female_prob
  )
  p$max_age_months_total <- as.integer(mlt$n_tot - 1L)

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

  if (is.null(init_pop)) {
    init_pop <- build_seasonal_initial_state(
      n0 = p$n0_2014_free_swimming,
      schedule = sched_eff,
      incubation_months = incubation_months,
      shares = c(
        MH_TableHead = p$init_share_tablehead,
        MH_SwanBasin = p$init_share_swanbasin,
        MH_WHA = p$init_share_wha
      ),
      female_prob = p$offspring_female_prob,
      deep_share = p$egg_depth_deep_share,
      include_eggs_in_population = TRUE
    )$population
  }

  litter_expr <- if (incubation_months > 0L) {
    ~ wild_eggs_per_mature_female
  } else {
    ~ wild_eggs_per_mature_female * egg_hatch_surv_benign *
      ifelse(catastrophe_event, (1 - catastrophe_adult_mort)^catastrophe_egg_mort_mult, 1.0)
  }

  do_mult_expr <- quote(
    ifelse(
      stage == "egg",
      ifelse(
        depth_stratum == ">15m",
        ifelse(patch_id == "MH_TableHead", egg_surv_deep_th,
          ifelse(patch_id == "MH_SwanBasin", egg_surv_deep_sb, ifelse(patch_id == "MH_WHA", egg_surv_deep_wha, 1.0))),
        ifelse(patch_id == "MH_TableHead", egg_surv_shal_th,
          ifelse(patch_id == "MH_SwanBasin", egg_surv_shal_sb, ifelse(patch_id == "MH_WHA", egg_surv_shal_wha, 1.0)))
      ),
      ifelse(
        (age - incubation_months) < 48L,
        ifelse(patch_id == "MH_TableHead", juv_surv_th,
          ifelse(patch_id == "MH_SwanBasin", juv_surv_sb, ifelse(patch_id == "MH_WHA", juv_surv_wha, 1.0))),
        ifelse(patch_id == "MH_TableHead", adult_surv_th,
          ifelse(patch_id == "MH_SwanBasin", adult_surv_sb, ifelse(patch_id == "MH_WHA", adult_surv_wha, 1.0)))
      )
    )
  )

  surv_prob_formula <- if (isTRUE(pedigree)) {
    stats::as.formula(call("~", call("pmin", 1, call("pmax", 0, substitute(
      ifelse(
        stage == "egg",
        ifelse(incubation_months > 0L, egg_hatch_surv_benign^(1 / max(1L, incubation_months)), 0),
        rate("p_surv_month")
      ) *
        ifelse(released_new, captive_post_release_surv_mult^(1 / 12), 1.0) *
        inbreeding_multiplier(pedigree_F, inbreeding_lethal_equivalents / 12) *
        DO_MULT,
      list(DO_MULT = do_mult_expr)
    )))))
  } else {
    stats::as.formula(call("~", call("pmin", 1, call("pmax", 0, substitute(
      ifelse(
        stage == "egg",
        ifelse(incubation_months > 0L, egg_hatch_surv_benign^(1 / max(1L, incubation_months)), 0),
        rate("p_surv_month")
      ) *
        ifelse(released_new, captive_post_release_surv_mult^(1 / 12), 1.0) *
        DO_MULT,
      list(DO_MULT = do_mult_expr)
    )))))
  }

  mod <- OpenPVA::pva_model(
    params = p,
    rates = mlt$rates,
    init = init_pop,
    n_steps = n_steps,
    fields = list(
      stage = "free_swimming",
      depth_stratum = "free_swimming",
      patch_id = "MH_TableHead",
      mature = FALSE,
      released_new = FALSE,
      wildborn = TRUE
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
        egg_surv_month_shallow = NULL
      ),
      .default_do_globals()
    ),
    name = name,
    dt = 1 / 12,
    pedigree = isTRUE(pedigree),
    initial_census = TRUE
  )

  if (!is.null(env_tape)) {
    mod <- mod |>
      OpenPVA::step_process(
        make_tape_environment_process(
          env_tape,
          params = p,
          dt = 1 / 12,
          phys_model = phys_model,
          demand_system = demand_system,
          action = action,
          incubation_months = incubation_months,
          do_response_mode = do_response_mode
        ),
        uses = character()
      )
    if (isTRUE(p$enable_catastrophe)) {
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
            has_stage_field = TRUE,
            incubation_months = incubation_months
          ),
          uses = character()
        )
    }
  } else {
    mod <- mod |>
      OpenPVA::step_environment(
        name = "seasonal_environment",
        do_pct = ~do_baseline_pre2009_pct
      ) |>
      OpenPVA::step_catastrophe(
        name = "warm_catastrophe",
        probability = ~ ifelse((time %% 12L) < 6L, 1 - (1 - catastrophe_annual_prob)^(1 / 6), 0),
        mortality = ~ ifelse(
          stage == "egg",
          1 - (1 - catastrophe_adult_mort)^catastrophe_egg_mort_mult,
          ifelse(
            (age - incubation_months) < 48L,
            1 - (1 - catastrophe_adult_mort)^catastrophe_juv_mort_mult,
            catastrophe_adult_mort
          )
        ),
        global = "catastrophe_event",
        enabled = ~enable_catastrophe
      )
  }

  mod <- mod |>
    OpenPVA::step_survival(
      name = "monthly_survival",
      probability = surv_prob_formula
    ) |>
    OpenPVA::step_dispersal(
      name = "monthly_dispersal",
      transition = ~dispersal_matrix_month,
      eligible = ~ stage == "free_swimming",
      field = "patch_id",
      enabled = ~enable_dispersal
    ) |>
    OpenPVA::step_age(
      name = "age_monthly",
      increment = 1L
    )

  if (incubation_months > 0L) {
    mod <- mod |>
      demographic_assignment(
        name = "egg_hatching",
        field = "stage",
        value = "free_swimming",
        select = ~ stage == "egg" & age >= incubation_months
      )
  }

  mod <- mod |>
    OpenPVA::step_assign(
      name = "clear_release_flag",
      field = "released_new",
      value = FALSE,
      select = ~ released_new & (age - incubation_months) >= 24L
    ) |>
    demographic_assignment(
      name = "maturation",
      field = "mature",
      value = TRUE,
      eligible = ~ stage == "free_swimming" & !mature,
      probability = ~ rate("p_mature_hazard_month")
    ) |>
    OpenPVA::step_reproduction(
      name = "reproduction",
      breeding_probability = ~ ifelse(
        stage == "free_swimming" & sex == "F" & mature &
          ((age - incubation_months) %% 12L == 0L) & (age > incubation_months),
        breeding_prob_baseline,
        0
      ),
      litter_size = OpenPVA::litter_poisson(litter_expr),
      offspring_sex = OpenPVA::offspring_sex_bernoulli(~offspring_female_prob),
      inherit = "patch_id",
      newborn_fields = list(
        stage = if (incubation_months > 0L) "egg" else "free_swimming",
        depth_stratum = if (incubation_months > 0L) "unset" else "free_swimming",
        mature = FALSE,
        released_new = FALSE,
        wildborn = TRUE
      )
    )

  if (incubation_months > 0L) {
    mod <- mod |>
      demographic_assignment(
        name = "assign_egg_depth_deep",
        field = "depth_stratum",
        value = ">15m",
        eligible = ~ stage == "egg" & depth_stratum == "unset",
        probability = ~egg_depth_deep_share
      ) |>
      demographic_assignment(
        name = "assign_egg_depth_shallow",
        field = "depth_stratum",
        value = "0-15m",
        select = ~ stage == "egg" & depth_stratum == "unset"
      )
  }

  mod |>
    OpenPVA::step_remove(
      name = "experimental_dam_removal",
      probability = 1.0,
      eligible = ~ stage == "free_swimming" & sex == "F" & mature,
      cause = "experimental_dam_removal",
      when = ~ time == dam_removal_month,
      enabled = ~enable_dam_removal
    ) |>
    OpenPVA::step_survey(
      name = "seasonal_gillnet_survey",
      field = "gillnet_catch",
      eligible = ~ stage == "free_swimming",
      detection = ~ pmin(
        1,
        pmax(0, survey_q * plogis(cpue_selectivity_slope * (rate("tl_mm_month") - cpue_selectivity_l50_mm)))
      ),
      when = ~ (time %% 6L) == 5L,
      enabled = ~enable_survey
    ) |>
    OpenPVA::step_census(
      name = "monthly_native_census",
      metrics = list(
        n_total_including_eggs = ~N,
        n_alive = ~ sum(stage == "free_swimming"),
        n_eggs = ~ sum(stage == "egg"),
        n_female = ~ sum(stage == "free_swimming" & sex == "F"),
        n_male = ~ sum(stage == "free_swimming" & sex == "M"),
        n_mature_f = ~ sum(stage == "free_swimming" & sex == "F" & mature),
        n_hatchlings_mo = ~ sum(stage == "free_swimming" & age == incubation_months),
        n_tablehead = ~ sum(stage == "free_swimming" & patch_id == "MH_TableHead"),
        n_swanbasin = ~ sum(stage == "free_swimming" & patch_id == "MH_SwanBasin"),
        n_wha = ~ sum(stage == "free_swimming" & patch_id == "MH_WHA"),
        n_bathurst = ~ sum(stage == "free_swimming" & patch_id == "Bathurst")
      )
    )
}
