# Run separately under 2.4.0 and 2.4.1. The same small, fixed-seed runs
# should yield identical biological records across the reporting upgrade.
source("scripts/v1_setup.R")
source("R/model_annual.R")
source("R/model_seasonal_native.R")
engine <- as.character(utils::packageVersion("OpenPVA"))
modern <- identical(engine, "2.4.1")
stopifnot(modern || identical(engine, "2.4.0"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--write", "--figures")))
audit <- "docs/evidence/baseline/engine.csv"
out <- "outputs/baseline/engine"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("scripts/check_openpva_feedback.R")

# The exact condition for a uniform fertility multiplier is on R0,
# including when births straddle the chosen unit of calendar time.
half_year <- function(d) life_table_metrics(c(1,1,1,0), d*c(0,4/3,0,8/3),
                                           timing = "post_breeding", plus_group = FALSE)
y <- half_year(1)
stopifnot(abs(y$lambda^2-4) < 1e-10, abs(y$R0-4) < 1e-10,
          abs(y$generation_time/2-5/6) < 1e-10,
          abs(y$cohort_generation_time/2-7/6) < 1e-10,
          abs(half_year(1/y$lambda^2)$lambda^2-1) < 1e-10)

# Reporting is tested independently of the demographic records.
for (dt in c(1, 1/2, 1/12)) {
  f <- clock_case(dt)
  for (initial in c(FALSE, TRUE)) {
    u <- summarise_pva(f, threshold = 2, include_initial = initial)
    v <- summarise_trajectory(f, threshold = 2, include_initial = initial)
    if (modern) {
      stopifnot(u$dt == dt, u$horizon_elapsed == 12 * dt,
                u$elapsed_to_threshold_mean == 6 * dt,
                u$elapsed_to_threshold_median == 6 * dt,
                u$elapsed_to_threshold_restricted_mean == 6 * dt,
                u$elapsed_to_threshold_restricted_mcse == 0,
                all(v$dt == dt), all(v$elapsed == v$year * dt),
                all(is.na(summarise_trajectory(f$census)$elapsed)),
                summarise_pva(f$census, dt = dt)$horizon_elapsed == 12 * dt)
    } else stopifnot(is.null(u$horizon_elapsed), is.null(v$elapsed))
  }
}
if (modern) {
  design <- data.frame(dt = c(2, 3), member = c("first", "second"))
  trial <- run_pva_ensemble(design, function(row) {
    list(n_steps = 6L, dt = row$dt / 12,
         init_fun = function() pva_population(sex = c("F", "M"), age = 1:2),
         processes = list(census_process()))
  }, n_runs = 2L, seed = 906)
  stopifnot(!anyDuplicated(names(trial)), identical(trial$member, design$member),
            identical(trial$dt, design$dt), all(trial$summary.dt == design$dt / 12),
            all(trial$horizon_elapsed == design$dt / 2))
}

# The prototype models are a regression fixture. Their environmental
# switches are independent of the new conditional baseline experiments.
set.seed(91027)
bundle <- load_skate_parameters()
size <- list(n0_2014_free_swimming = 400L)
models <- list(
  annual = build_annual_model(bundle, n_steps = 2L, overrides = size),
  monthly = build_seasonal_model(bundle, n_years = 2L, overrides = size),
  native = build_seasonal_native_model(bundle, n_years = 2L, overrides = size)
)
hash <- function(x) {
  p <- tempfile()
  on.exit(unlink(p))
  writeBin(serialize(x, NULL, version = 2L), p)
  unname(tools::sha256sum(p))
}
check_axes <- function(fit, id, dt) {
  p <- file.path(out, paste0("axes-", engine, "-", id, ".pdf"))
  grDevices::pdf(p, width = 8, height = 5)
  on.exit(grDevices::dev.off())
  for (type in c("trajectory", "risk", "accounting")) {
    for (mode in if (modern) c("auto", "elapsed", "interval") else "auto") {
      if (modern) {
        plot(fit, type = type, time_axis = mode)
      } else plot(fit, type = type)
      ticks <- graphics::par("usr")[1:2]
      units <- if (modern && mode != "interval") dt else 1
      n <- fit$scenario$n_steps
      lim <- if (type == "accounting") c(.5, n + .5) else c(0, n)
      # Default xaxs = "r" adds four percent at each end.
      expected <- (lim + c(-.04, .04) * diff(lim)) * units
      stopifnot(max(abs(expected - ticks)) < 1e-9)
    }
  }
}
records <- do.call(rbind, lapply(names(models), function(id) {
  m <- models[[id]]
  desc <- OpenPVA::describe_lifecycle(m)
  fields <- switch(id, annual = "maturation", monthly = "monthly_age_maturation",
                   native = c("egg_hatching", "maturation", "assign_egg_depth_deep",
                              "assign_egg_depth_shallow"))
  roles <- desc$role[match(fields, desc$name)]
  stopifnot(all(roles == if (modern || id == "monthly") "demography" else "management"),
            !anyNA(roles))
  spec <- OpenPVA::compile_scenario(m, n_runs = 4L, seed = 9001L)
  fit <- OpenPVA::run_scenario(spec)
  parallel_fit <- OpenPVA::run_scenario(spec, parallel = TRUE, workers = 2L)
  keep <- c("census", "events", "accounting")
  stopifnot(all(vapply(keep, function(k) identical(fit[[k]], parallel_fit[[k]]), logical(1))),
            all(OpenPVA::summarise_accounting(fit)$reconciled))
  check_axes(fit, id, spec$dt)
  if (modern && "--figures" %in% args) {
    file <- paste0("docs/figures/baseline-lifecycle-", id, ".png")
    grDevices::png(file, width = 2500, height = 1400, res = 160)
    plot(m, main = switch(id, annual = "Annual life cycle", monthly = "Monthly life cycle with a separate egg inventory",
                          native = "Monthly life cycle with individual eggs"))
    grDevices::dev.off()
    if (id == "monthly") {
      grDevices::png("docs/figures/baseline-clock.png", width = 2000, height = 880, res = 165)
      graphics::par(mfrow = c(1, 2), mar = c(4.3, 4.5, 3, .8))
      plot(fit, main = "Monthly test run, default axis")
      plot(fit, main = "Same run by interval", time_axis = "interval")
      grDevices::dev.off()
    }
  }
  data.frame(model = id, runs = spec$n_runs, steps = spec$n_steps,
             census = hash(fit$census), events = hash(fit$events),
             accounting = hash(fit$accounting))
}))
if ("--write" %in% args) {
  stopifnot(!modern)
  write.csv(records, audit, row.names = FALSE)
}
stopifnot(identical(records, read.csv(audit)))
engine_hash <- v1_engine_fingerprint()
print(engine_hash)
if (getRversion() == "4.6.2") {
  expected <- if (modern) {
    c("285", "6c5c3a24108cc0ca4ba7df4af0a0053ee05d10d40a285c3735bf51dca8a7f09c")
  } else {
    c("280", "82376fe5803cb85419127a14ad1461c8137ba675fca24f786455b9034fd88465")
  }
  stopifnot(identical(unname(engine_hash), expected))
}
cat(engine, "passed the time, role, accounting, movement and cross-release tests.\n")
