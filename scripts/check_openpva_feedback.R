# Standalone reproductions of V25-07, V25-08 and V25-06, tested with OpenPVA 2.4.0.
# Run with Rscript --vanilla check_openpva_feedback.R from any directory.
# No study data required. Assertions describe the baseline for comparison.
library(OpenPVA)
cat("OpenPVA", as.character(packageVersion("OpenPVA")), "\n")

# One animal is removed at the end of the sixth interval. Time is in years here.
clock_case <- function(dt) {
  model <- pva_model(
    init = pva_population(sex = c("F", "M"), age = c(0L, 0L)),
    n_steps = 12L, dt = dt
  ) |>
    step_remove(count = 1L, when = ~time == 5L) |>
    step_census()
  run_scenario(compile_scenario(model, n_runs = 2L, seed = 81L))
}

times <- do.call(rbind, lapply(c(1, 1/2, 1/12), function(dt) {
  result <- clock_case(dt)
  stopifnot(result$scenario$dt == dt)
  for (initial in c(TRUE, FALSE)) {
    path <- summarise_trajectory(result, threshold = 2, include_initial = initial)
    risk <- summarise_pva(result, threshold = 2, include_initial = initial)
    stopifnot(
      identical(as.integer(path$year), seq.int(if (initial) 0L else 1L, 12L)),
      risk$horizon == 12, risk$time_to_threshold_mean == 6,
      risk$time_to_threshold_median == 6, risk$time_to_threshold_restricted_mean == 6,
      risk$p_ever_below == 1, risk$p_below_at_horizon == 1
    )
  }
  data.frame(dt, last_year_column = tail(path$year, 1), horizon = risk$horizon,
             crossing = risk$time_to_threshold_mean, elapsed_at_end = risk$horizon * dt,
             elapsed_at_crossing = risk$time_to_threshold_mean * dt)
}))
print(times, row.names = FALSE)
# To inspect the default x-axis label, plot(clock_case(1/12), type = "risk").
# The same label occurs for type = "trajectory" and type = "accounting".

# A single reproductive pulse of four daughters at age two. All survive to
# reproduction. Post-breeding census, no plus group. R0 = 4 and lambda = 2.
pulse <- function(d) {
  life_table_metrics(survival = c(1, 1, 0), fecundity = c(0, 0, 4 * d),
                     timing = "post_breeding", plus_group = FALSE)
}
base <- pulse(1)
stopifnot(abs(base$R0 - 4) < 1e-12, abs(base$lambda - 2) < 1e-12)
for (feedback in list(beverton_holt_multiplier, ricker_multiplier)) {
  at_capacity <- function(g) feedback(n = 100, capacity = 100, growth = g)
  by_lambda <- pulse(at_capacity(base$lambda))
  by_R0 <- pulse(at_capacity(base$R0))
  stopifnot(abs(by_lambda$lambda - sqrt(2)) < 1e-12,
            abs(by_R0$lambda - 1) < 1e-12,
            abs(by_R0$R0 - 1) < 1e-12)
}
cat(sprintf(paste0("Both feedback curves, applied once to fertility at capacity:\n",
                   "  growth = lambda -> lambda(K) = %.6f\n",
                   "  growth = R0     -> lambda(K) = %.6f\n"),
            by_lambda$lambda, by_R0$lambda))

# An environment step supplies a different transition matrix each interval.
# Deterministic rows here make it possible to check the path A -> B -> A.
supply <- pva_process(
  name = "habitat", role = "environment", writes = "globals.P",
  run = function(state, context, params) {
    zones <- c("A", "B")
    P <- matrix(rep(c(0, 1), 2L), nrow = 2L, byrow = TRUE, dimnames = list(zones, zones))
    if (context$time == 1L) P[,] <- 1 - P
    state$globals$P <- P
    pva_result(state)
  }
)
movement <- pva_model(
  init = pva_population(sex = "F", age = 1L, patch_id = "A"),
  n_steps = 2L, fields = list(patch_id = "A")
) |>
  step_process(supply, uses = character()) |>
  step_dispersal(
    patches = c("A", "B"), requires = "globals.P", uses = character(),
    destination = function(rows, pop, state, context, params) {
      P <- state$globals$P
      stopifnot(identical(rownames(P), c("A", "B")), identical(colnames(P), rownames(P)),
                all(is.finite(P)), all(P >= 0), all(abs(rowSums(P) - 1) < 1e-12))
      origins <- match(pop$patch_id[rows], rownames(P))
      stopifnot(!anyNA(origins))
      colnames(P)[1L + (runif(length(rows)) >= P[origins, 1L])]
    }
  ) |>
  step_census(metrics = list(at_A = ~sum(patch_id == "A")))
moved <- run_scenario(compile_scenario(movement, n_runs = 1L, seed = 81L))
stopifnot(identical(as.numeric(moved$census$at_A), c(1, 0, 1)),
          all(summarise_accounting(moved)$reconciled))
cat("Time-varying movement via step_dispersal(): A -> B -> A, accounting reconciled.\n")
