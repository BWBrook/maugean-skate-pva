# Annual post-breeding (dt = 1 yr, 1 Nov boundary) Maugean skate PVA blueprint
# Built on the OpenPVA 2.4 authoring layer.
# Phase 3B.1 fixes:
# - Rebuilds supplied schedule when overrides change max_age (preserving maturity_col/longevity_mode) & guards age >= max_age
# - Propagates bundle$params$captive_release_annual_n & captive_release_age dynamically unless explicitly overridden
# - Wires zone-specific free-swimming & incubation-scaled egg DO survival multipliers + hydro flow window

build_annual_model <- function(
    bundle,
    schedule = NULL,
    n_steps = 27L,
    init_pop = NULL,
    enable_catastrophe = FALSE,
    enable_dispersal = TRUE,
    enable_release = FALSE,
    enable_survey = TRUE,
    pedigree = FALSE,
    repro_single_pulse = FALSE,
    do_env_sd_active = 0.0,
    catastrophe_annual_prob = NULL,
    catastrophe_adult_mort = NULL,
    captive_release_annual_n = NULL,
    captive_release_age = NULL,
    release_n_years = 5L,
    survey_q = 0.05,
    env_tape = NULL,
    phys_model = NULL,
    demand_system = c("imas_epa", "wallis_lower"),
    action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0),
    do_response_mode = c("logistic", "deficit_hazard"),
    acute_hypoxia_mode = c("unresolved_catastrophe", "resolved_do_extremes"),
    overrides = list(),
    name = "maugean_skate_annual") {
  # Preserve the v2.4.0 acceptance run alongside the 2.4.1 role annotation.
  demographic_assignment <- if ("role" %in% names(formals(OpenPVA::step_assign))) {
    function(model, ...) OpenPVA::step_assign(model, ..., role = "demography")
  } else OpenPVA::step_assign
  demand_system <- match.arg(demand_system)
  do_response_mode <- match.arg(do_response_mode)
  acute_hypoxia_mode <- match.arg(acute_hypoxia_mode)

  explicit <- list(
    enable_catastrophe = isTRUE(enable_catastrophe),
    enable_dispersal = isTRUE(enable_dispersal),
    enable_release = isTRUE(enable_release),
    enable_survey = isTRUE(enable_survey),
    do_env_sd_active = as.numeric(do_env_sd_active),
    catastrophe_annual_prob = if (!is.null(catastrophe_annual_prob)) as.numeric(catastrophe_annual_prob) else NULL,
    catastrophe_adult_mort = if (!is.null(catastrophe_adult_mort)) as.numeric(catastrophe_adult_mort) else NULL,
    captive_release_annual_n = if (!is.null(captive_release_annual_n)) as.integer(captive_release_annual_n) else NULL,
    captive_release_age = if (!is.null(captive_release_age)) as.integer(captive_release_age) else NULL,
    release_n_years = as.integer(release_n_years),
    survey_q = as.numeric(survey_q)
  )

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
  p$captive_release_annual_n <- as.integer(p$captive_release_annual_n)
  p$captive_release_age <- as.integer(p$captive_release_age)

  schedule <- .sync_schedule_with_params(bundle, schedule = schedule, p = p, overrides = overrides)

  p$dispersal_matrix <- build_gravity_dispersal(
    shares = c(
      MH_TableHead = p$init_share_tablehead,
      MH_SwanBasin = p$init_share_swanbasin,
      MH_WHA = p$init_share_wha
    ),
    mean_departure = p$disp_mh_annual,
    dt = 1.0,
    include_bathurst = TRUE
  )

  if (is.null(init_pop)) {
    init_pop <- build_initial_population(
      n0 = p$n0_2014_free_swimming,
      schedule = schedule,
      shares = c(
        MH_TableHead = p$init_share_tablehead,
        MH_SwanBasin = p$init_share_swanbasin,
        MH_WHA = p$init_share_wha
      ),
      female_prob = p$offspring_female_prob
    )
  }

  surv_prob_formula <- if (isTRUE(pedigree)) {
    ~ pmin(1, pmax(
      0,
      ifelse(
        age >= max_age,
        0,
        rate("p_surv") *
          ifelse(released_new, captive_post_release_surv_mult, 1.0) *
          inbreeding_multiplier(pedigree_F, inbreeding_lethal_equivalents) *
          ifelse(
            age < 4L,
            ifelse(patch_id == "MH_TableHead", juv_surv_th,
              ifelse(patch_id == "MH_SwanBasin", juv_surv_sb, ifelse(patch_id == "MH_WHA", juv_surv_wha, 1.0))),
            ifelse(patch_id == "MH_TableHead", adult_surv_th,
              ifelse(patch_id == "MH_SwanBasin", adult_surv_sb, ifelse(patch_id == "MH_WHA", adult_surv_wha, 1.0)))
          )
      )
    ))
  } else {
    ~ pmin(1, pmax(
      0,
      ifelse(
        age >= max_age,
        0,
        rate("p_surv") *
          ifelse(released_new, captive_post_release_surv_mult, 1.0) *
          ifelse(
            age < 4L,
            ifelse(patch_id == "MH_TableHead", juv_surv_th,
              ifelse(patch_id == "MH_SwanBasin", juv_surv_sb, ifelse(patch_id == "MH_WHA", juv_surv_wha, 1.0))),
            ifelse(patch_id == "MH_TableHead", adult_surv_th,
              ifelse(patch_id == "MH_SwanBasin", adult_surv_sb, ifelse(patch_id == "MH_WHA", adult_surv_wha, 1.0)))
          )
      )
    ))
  }

  mod <- OpenPVA::pva_model(
    params = p,
    rates = schedule$rates,
    init = init_pop,
    n_steps = as.integer(n_steps),
    fields = list(
      patch_id = "MH_TableHead",
      mature = FALSE,
      released_new = FALSE,
      wildborn = TRUE,
      age_months = 0L
    ),
    globals = c(
      list(
        catastrophe_event = FALSE,
        month_in_year = 1L,
        season = "annual",
        do_shallow = p$do_baseline_pre2009_pct,
        do_mid = p$do_baseline_pre2009_pct,
        do_deep = p$do_baseline_pre2009_pct,
        egg_surv_month_deep = NULL,
        egg_surv_month_shallow = NULL
      ),
      .default_do_globals()
    ),
    name = name,
    dt = 1.0,
    pedigree = isTRUE(pedigree),
    initial_census = TRUE
  )

  if (!is.null(env_tape)) {
    mod <- mod |>
      OpenPVA::step_process(
        make_tape_environment_process(
          env_tape,
          params = p,
          dt = 1.0,
          phys_model = phys_model,
          demand_system = demand_system,
          action = action,
          incubation_months = as.integer(round(p$egg_incubation_months)),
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
            dt = 1.0,
            warm_only = FALSE,
            acute_hypoxia_mode = acute_hypoxia_mode,
            has_stage_field = FALSE
          ),
          uses = character()
        )
    }
  } else {
    mod <- mod |>
      OpenPVA::step_environment(
        name = "harbour_environment",
        do_anomaly = OpenPVA::env_ar1(sd = ~do_env_sd_active, phi = ~do_ar1_phi),
        do_pct = ~ pmin(100, pmax(0, do_baseline_pre2009_pct + do_anomaly))
      ) |>
      OpenPVA::step_catastrophe(
        name = "acute_hypoxia",
        probability = ~catastrophe_annual_prob,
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
      name = "annual_survival",
      probability = surv_prob_formula
    ) |>
    OpenPVA::step_dispersal(
      name = "zone_dispersal",
      transition = ~dispersal_matrix,
      field = "patch_id",
      enabled = ~enable_dispersal
    ) |>
    OpenPVA::step_age(
      name = "age_annual",
      increment = 1L
    ) |>
    OpenPVA::step_assign(
      name = "clear_release_flag",
      field = "released_new",
      value = FALSE,
      select = ~released_new
    ) |>
    demographic_assignment(
      name = "maturation",
      field = "mature",
      value = TRUE,
      eligible = ~ !mature,
      probability = ~ rate("p_mature_hazard")
    ) |>
    OpenPVA::step_reproduction(
      name = "reproduction",
      breeding_probability = ~ ifelse(sex == "F" & mature, breeding_prob_baseline, 0),
      litter_size = OpenPVA::litter_poisson(
        ~ wild_eggs_per_mature_female * egg_hatch_surv_benign *
          ifelse(catastrophe_event, (1 - catastrophe_adult_mort)^catastrophe_egg_mort_mult, 1.0) *
          (
            egg_depth_deep_share * ifelse(patch_id == "MH_TableHead", egg_surv_deep_th,
              ifelse(patch_id == "MH_SwanBasin", egg_surv_deep_sb, ifelse(patch_id == "MH_WHA", egg_surv_deep_wha, 1.0))) +
            (1 - egg_depth_deep_share) * ifelse(patch_id == "MH_TableHead", egg_surv_shal_th,
              ifelse(patch_id == "MH_SwanBasin", egg_surv_shal_sb, ifelse(patch_id == "MH_WHA", egg_surv_shal_wha, 1.0)))
          )
      ),
      offspring_sex = OpenPVA::offspring_sex_bernoulli(~offspring_female_prob),
      inherit = "patch_id",
      newborn_fields = list(
        mature = FALSE,
        released_new = FALSE,
        wildborn = TRUE,
        age_months = 0L
      ),
      when = if (isTRUE(repro_single_pulse)) ~ time == 0L else TRUE
    ) |>
    OpenPVA::step_introduce(
      name = "captive_release",
      count = ~captive_release_annual_n,
      fields = list(
        sex = c("F", "M"),
        age = ~as.integer(captive_release_age),
        age_months = ~as.integer(captive_release_age * 12L),
        patch_id = "MH_TableHead",
        mature = FALSE,
        released_new = TRUE,
        wildborn = FALSE
      ),
      source = "taroona_release",
      when = ~ time < release_n_years,
      enabled = ~enable_release
    ) |>
    OpenPVA::step_survey(
      name = "gillnet_survey",
      field = "gillnet_catch",
      detection = ~ pmin(
        1,
        pmax(0, survey_q * plogis(cpue_selectivity_slope * (rate("tl_mm_vbgf") - cpue_selectivity_l50_mm)))
      ),
      enabled = ~enable_survey
    ) |>
    OpenPVA::step_census(
      name = "census",
      metrics = list(
        n_alive = ~N,
        n_female = ~ sum(sex == "F"),
        n_male = ~ sum(sex == "M"),
        n_mature = ~ sum(mature),
        n_mature_f = ~ sum(sex == "F" & mature),
        n_wildborn_mature = ~ sum(wildborn & mature),
        n_age0 = ~ sum(age == 0L),
        n_age2 = ~ sum(age == 2L),
        n_age4_f = ~ sum(sex == "F" & age == 4L),
        n_max_age_obs = ~ ifelse(N > 0L, max(age), -1L),
        n_tablehead = ~ sum(patch_id == "MH_TableHead"),
        n_swanbasin = ~ sum(patch_id == "MH_SwanBasin"),
        n_wha = ~ sum(patch_id == "MH_WHA"),
        n_bathurst = ~ sum(patch_id == "Bathurst")
      )
    )
}
