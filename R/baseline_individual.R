# Conditional density feedback on the public steps of the transfer model.
# This keeps the archived model and OpenPVA source unchanged. A separate
# reference test rebuilds the unmodified model with exogenous rates.
baseline_regulated_spec <- function(draw, path, schedule, dd, runs, seed) {
  stopifnot(dd$locus %in% c("fertility", "nursery"), dd$r0 > 1, dd$K > 0)
  m <- v1_handoff_model(draw, path, schedule)
  s <- OpenPVA::compile_scenario(m, n_runs = runs, seed = seed)
  steps <- s$processes
  ids <- vapply(steps, "[[", character(1), "name")
  stopifnot(identical(unname(ids), c("recorded_exposures","monthly_survival","monthly_dispersal",
    "monthly_age_maturation","capsule_incubation_hatch","oviposition","census")))
  density <- OpenPVA::pva_process("competition",
    run = function(state, context, params) {
      n <- sum(state$population$alive)
      d <- params$multiplier(n, params$K, params$r0)
      state$globals$competition <- d
      OpenPVA::pva_result(state, OpenPVA::pva_events("density_multiplier", d, params$locus))
    }, params = dd, requires = "population.alive", writes = "globals.competition",
    role = "demography")
  if (dd$locus == "nursery") {
    # One joint Bernoulli survival draw per animal. Only the first two
    # years receive the shared 24-month log penalty.
    steps[[2L]] <- OpenPVA::survival_process(
      probability = function(pop, state, context, params) {
        g <- state$globals
        ages <- pop$age_months
        pos <- ages %/% 12L + 1L
        annual <- ifelse(pop$sex == "F", params$f[pos], params$m[pos])
        juvenile <- c(g$juv_surv_th, g$juv_surv_sb, g$juv_surv_wha)
        extra <- ifelse(ages < 48L, juvenile[match(pop$patch_id, params$zones)], g$adult_mult)
        annual^(1/12)*extra*ifelse(ages < 24L, g$competition^(1/24), 1)
      }, params = list(f = schedule$female$p_surv, m = schedule$male$p_surv, zones = .V1_ZONES),
      name = "monthly_survival", requires = c("population.sex","population.age_months",
        "population.patch_id","globals.competition","globals.juv_surv_th",
        "globals.juv_surv_sb","globals.juv_surv_wha","globals.adult_mult"))
  } else {
    ov <- steps[[6L]]
    steps[[6L]] <- OpenPVA::pva_process("oviposition",
      run = function(state, context, params) {
        p <- params$laying
        p$E <- p$E*state$globals$competition
        params$execute(state, context, p)
      }, params = list(laying = ov$params, execute = ov$run),
      requires = c(ov$requires, "globals.competition"), writes = ov$writes,
      creates = ov$creates, role = "demography")
  }
  OpenPVA::scenario_spec("density_check", s$n_runs, s$n_steps, s$init_fun,
                         c(list(density), steps), seed = s$seed, dt = s$dt,
                         initial_census = s$initial_census)
}

# A new founder inventory from the benign equilibrium. No archived animal
# records or unknown pedigree links are used.
baseline_equilibrium_draw <- function(x, l, dd, n, seed) {
  weights <- baseline_equilibrium(l, dd)
  a <- outer(x$pi, weights[l$free])
  m <- sweep(a, 2L, unlist(lapply(l$s[c("female","male")], function(df)
    df$p_mature[(seq_len(x$n)-1L)%/%12L + 1L])), "*")
  f <- expand.grid(patch_id = .V1_ZONES, age_months = seq_len(x$n)-1L,
                   sex = c("F","M"), mature = c(FALSE, TRUE), stringsAsFactors = FALSE)
  f$mass <- c(a-m, m)
  e <- expand.grid(patch_id = .V1_ZONES, elapsed_months = seq_len(x$tau)-1L,
                   depth_stratum = c("0-15m",">15m"), stringsAsFactors = FALSE)
  share <- x$bundle$params$egg_depth_deep_share
  q <- outer(x$pi, weights[l$eggs])
  e$mass <- c((1-share)*q, share*q)
  draw <- v1_handoff_draw(list(population = f, eggs = e, free = sum(a)), l$s, n, seed)
  draw$tau <- x$tau
  draw$deep <- share
  draw
}
