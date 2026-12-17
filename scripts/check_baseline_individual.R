source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_regulation.R")
source("R/baseline_individual.R")
write <- baseline_arg()
ctx <- baseline_context()
panel <- baseline_panels(ctx)$direct
l <- baseline_life(ctx$bundle, ctx$bundle$params$max_age, "p_mature", "cap_only", "operational")
path <- baseline_path(ctx, panel[1:12, , ], "both")
cases <- expand.grid(curve = c("BH", "Ricker"), locus = c("fertility", "nursery"),
                     size = c(400L,800L), stringsAsFactors = FALSE)
# Recompile the old density-independent model each month with the
# realised rate change baked directly into its parameter or annual table.
check_steps <- function(spec, draw, dd, seed) {
  set.seed(seed)
  state <- other <- spec$init_fun()
  steps <- spec$processes
  for (i in seq_along(path)) {
    n <- length(other$population$id)
    d <- if (dd$curve == "BH") 1/(1+(dd$r0-1)*n/dd$K) else dd$r0^(-n/dd$K)
    ref <- l$s
    if (dd$locus == "fertility") {
      ref$params$E <- l$s$params$E*d
    } else {
      early <- ref$rates$age_min %in% 0:1
      ref$rates$p_surv[early] <- ref$rates$p_surv[early] * sqrt(d)
    }
    fixed <- OpenPVA::compile_scenario(v1_handoff_model(draw, path, ref),
                                       n_runs = 1L, seed = seed)
    before <- .Random.seed
    a <- OpenPVA::execute_processes(state, steps, time = i-1L, dt = spec$dt)
    after <- .Random.seed
    assign(".Random.seed", before, envir = .GlobalEnv)
    b <- OpenPVA::execute_processes(other, fixed$processes, time = i-1L, dt = spec$dt)
    state <- a$state
    other <- b$state
    stopifnot(identical(.Random.seed, after), identical(a$census, b$census),
              abs(state$globals$competition-d) < 1e-12,
              identical(state$population, other$population),
              identical(state$globals$capsules, other$globals$capsules),
              identical(state$next_id, other$next_id))
  }
  invisible(TRUE)
}
cases_checked <- lapply(seq_len(nrow(cases)), function(i) {
  z <- cases[i, ]
  dd <- baseline_feedback(z$curve, z$locus, 800L, l$r0)
  draw <- baseline_equilibrium_draw(ctx, l, dd, z$size, 130000L+i)
  spec <- baseline_regulated_spec(draw, path, l$s, dd, 4L, 131000L+i)
  check_steps(spec, draw, dd, 132000L+i)
  fit <- OpenPVA::run_scenario(spec, validation = "strict")
  other <- OpenPVA::run_scenario(spec, parallel = TRUE, workers = 2L)
  stopifnot(all(vapply(c("census","events","accounting"), function(k)
    identical(fit[[k]], other[[k]]), logical(1))), all(fit$census$bathurst == 0))
  free <- OpenPVA::summarise_accounting(fit)
  eggs <- verify_capsule_accounting(fit, length(draw$capsules$elapsed_months))
  D <- subset(fit$events, event_type == "density_multiplier")
  order <- match(paste(D$run, D$time), paste(free$run, free$time))
  count <- free$n_start[order]
  expected <- dd$multiplier(count, dd$K, dd$r0)
  stopifnot(nrow(free) == 48L, nrow(eggs) == 48L, nrow(D) == 48L,
            !anyDuplicated(order), all(free$reconciled), all(eggs$reconciled),
            max(abs(expected-D$value)) < 1e-12, all(count[D$time == 0] == z$size),
            length(unique(count)) > 1L, all(D$label == dd$locus))
  data.frame(z, K = dd$K, initial_eggs = length(draw$capsules$elapsed_months),
             multiplier_first = D$value[1], min_multiplier = min(D$value),
             max_multiplier = max(D$value), reconciled = nrow(eggs), months_exact = length(path))
})
baseline_table(do.call(rbind, cases_checked), "individual-feedback", write)
