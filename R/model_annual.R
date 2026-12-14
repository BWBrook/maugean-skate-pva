# Annual post-breeding (dt = 1 yr, 1 Nov boundary) Maugean skate PVA blueprint
# built on OpenPVA v2.4.0's native pva_model() + step_*() authoring layer.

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
    captive_release_annual_n = 0L,
    release_n_years = 5L,
    survey_q = 0.05,
    overrides = list(),
    name = "maugean_skate_annual") {
  if (is.null(schedule)) {
    schedule <- build_life_schedule(bundle$rates_table, max_age = bundle$params$max_age)
  }
  if (is.null(init_pop)) {
    init_pop <- build_initial_population(
      n0 = bundle$params$n0_2014_free_swimming,
      schedule = schedule,
      shares = c(
        MH_TableHead = bundle$params$init_share_tablehead,
        MH_SwanBasin = bundle$params$init_share_swanbasin,
        MH_WHA = bundle$params$init_share_wha
      ),
      female_prob = bundle$params$offspring_female_prob
    )
  }

  p <- bundle$params
  p$max_age <- schedule$params$max_age
  p$breeding_prob_baseline <- schedule$params$b
  p$wild_eggs_per_mature_female <- schedule$params$E
  p$egg_hatch_surv_benign <- schedule$params$H
  p$offspring_female_prob <- schedule$params$female_prob

  p$enable_catastrophe <- isTRUE(enable_catastrophe)
  p$enable_dispersal <- isTRUE(enable_dispersal)
  p$enable_release <- isTRUE(enable_release)
  p$enable_survey <- isTRUE(enable_survey)
  p$do_env_sd_active <- as.numeric(do_env_sd_active)
  if (!is.null(catastrophe_annual_prob)) {
    p$catastrophe_annual_prob <- as.numeric(catastrophe_annual_prob)
  }
  if (!is.null(catastrophe_adult_mort)) {
    p$catastrophe_adult_mort <- as.numeric(catastrophe_adult_mort)
  }
  p$captive_release_annual_n <- as.integer(captive_release_annual_n)
  p$release_n_years <- as.integer(release_n_years)
  p$survey_q <- as.numeric(survey_q)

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

  if (length(overrides)) {
    for (nm in names(overrides)) p[[nm]] <- overrides[[nm]]
  }

  surv_prob_formula <- if (isTRUE(pedigree)) {
    ~ pmin(1, pmax(
      0,
      rate("p_surv") *
        ifelse(released_new, captive_post_release_surv_mult, 1.0) *
        inbreeding_multiplier(pedigree_F, inbreeding_lethal_equivalents)
    ))
  } else {
    ~ pmin(1, pmax(
      0,
      rate("p_surv") * ifelse(released_new, captive_post_release_surv_mult, 1.0)
    ))
  }

  OpenPVA::pva_model(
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
    globals = list(catastrophe_event = FALSE),
    name = name,
    dt = 1.0,
    pedigree = isTRUE(pedigree),
    initial_census = TRUE
  ) |>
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
    ) |>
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
    OpenPVA::step_assign(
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
          ifelse(catastrophe_event, (1 - catastrophe_adult_mort)^catastrophe_egg_mort_mult, 1.0)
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
        age = 1L,
        age_months = 12L,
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
        n_age4_f = ~ sum(sex == "F" & age == 4L),
        n_tablehead = ~ sum(patch_id == "MH_TableHead"),
        n_swanbasin = ~ sum(patch_id == "MH_SwanBasin"),
        n_wha = ~ sum(patch_id == "MH_WHA"),
        n_bathurst = ~ sum(patch_id == "Bathurst")
      )
    )
}
