# Adversarial checks of calendars, labelled inputs and life-cycle timing.
source("scripts/baseline_setup.R")
source("R/baseline_projection.R")
source("R/baseline_regulation.R")
source("R/baseline_oxygen.R")
source("R/baseline_renewal.R")
source("R/baseline_restart.R")
ctx <- baseline_context()
panels <- baseline_panels(ctx)
case <- baseline_restart_case(ctx, panels, "HX", 0L)
y <- panels$direct[1:12, , ]
path <- baseline_path(ctx, y, "both")
stock <- baseline_stock(case$jan, ctx, 800L)
reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))

reject(baseline_dates("2026-01-02", 12))
reject(baseline_path(ctx, y, "egg", adult_loss = .25))
reject(baseline_path(ctx, y, "none", adult_loss = 1))
reject(baseline_path(ctx, y, "none", fishing = -1e-4))
reject(baseline_path(ctx, y, "none", start = "2026-02-01"))
reject(baseline_path(ctx, y[2:12, , ], "egg"))
reject(baseline_path(ctx, y[, 3:1, ], "both"))
reject(baseline_path(ctx, y[, , c(1:3,3L)], "both"))
reject(baseline_path(ctx, y[, , 1:2], "both"))
reject(baseline_path(ctx, y[, , 2:3], "egg", egg_band = "0-5m"))
reject(baseline_folds(panels$direct[-3, , ], "Jan"))
reject(baseline_folds(panels$direct[c(2,1,3:144), , ], "Jul"))
reject(baseline_project(ctx, stock, path[-7]))
reject(baseline_project(ctx, stock, c(path[1],path)))
reject(baseline_project(ctx, stock, path, hatch = 1.01))
reject(baseline_project(ctx, stock, path, share = -.1))
reject(baseline_nextgen(ctx, path[1:11]))
bad <- case$jan
bad$eggs$patch_id[1] <- "Bathurst"
reject(baseline_stock(bad, ctx))
bad <- case$jan
bad$population <- bad$population[-2, ]
reject(baseline_stock(bad, ctx))
bad <- stock
bad$upper[1] <- -1
reject(baseline_project(ctx, bad, path))
for (i in 1:4) {
  bad <- path
  if (i == 1L) bad[[1]]$transition[1,2] <- .8
  if (i == 2L) bad[[1]]$egg_surv_month_deep <- rev(bad[[1]]$egg_surv_month_deep)
  if (i == 3L) bad[[1]]$adult_mult <- 1.01
  if (i == 4L) bad[[1]]$juv_surv_th <- NULL
  reject(baseline_project(ctx, stock, bad))
  reject(baseline_nextgen(ctx, bad))
}
cat("Invalid cohorts, hazards, overlapping stress mechanisms and broken calendars rejected.\n")

# Changing held-out data can affect the score, never the forecast. Check
# both whole-year omission and a past-only fold with all future years altered.
x <- panels$direct[, , ">15m", drop = FALSE]
a <- baseline_oxygen_folds(x, "sentinel", "Jan")
at <- function(z, how) subset(z, rule == how & end_year == 2018)
for (how in c("leave_one","past_only")) {
  toy <- x
  test <- if (how == "leave_one") 7L else 7:12
  toy[unlist(baseline_folds(toy,"Jan")[test]), , ] <- 100
  b <- baseline_oxygen_folds(toy, "sentinel", "Jan")
  pre <- at(a, how)
  post <- at(b, how)
  fields <- c("length_block","length_shuffle","length_median","jump_block","jump_shuffle","jump_median")
  stopifnot(nrow(pre) == 8L, any(pre$longest != post$longest),
            identical(pre[fields], post[fields]))
}
cat("Withheld-year perturbations leave the six forecast summaries unchanged.\n")

# Uniform habitat within each layer gives a scalar cohort calculation.
# This distinguishes depth assignment once at laying from redrawing depth
# each month. Both it and the annual juvenile dose are calculated directly.
constant <- y
constant[, , "5-15m"] <- 50
constant[, , ">15m"] <- 12
p <- ctx$bundle$params
f <- ctx$schedule$female
v <- ctx$schedule$params
dose <- function(q) p$egg_hatch_surv_hypoxic_floor + (1-p$egg_hatch_surv_hypoxic_floor) *
  plogis((q-p$do_egg_half_surv_pct)*p$do_egg_logistic_slope)
J <- .15+.85*plogis((.65*50+.35*12-p$v1_juv_half_pct)*p$do_adult_logistic_slope)
age <- f$age_min
lx <- c(1, cumprod(head(f$p_surv,-1L)))
base <- sum(lx*f$p_mature*(1-p$gillnet_mort_post2024)^age*J^pmin(age,4)) *
  v$E*v$H*v$b*v$female_prob
fixed <- baseline_path(ctx, constant, "both")
for (d in c(0,.15,.5,.85,1)) {
  expected <- base*((1-d)*dose(50)+d*dose(12))
  redrawn <- base*((1-d)*dose(50)^(1/7)+d*dose(12)^(1/7))^7
  stopifnot(abs(baseline_nextgen(ctx, fixed, d)$rho-expected) < 1e-10)
  if (d == .5) stopifnot(abs(expected-redrawn) > .05)
}
# From zero free swimmers a single deposited cohort can restart recruitment.
# All eggs are in one zone at elapsed age six. A distinct cohort crosses
# its fourth birthday after exposure to the juvenile hazard in its origin.
empty <- stock
for (key in names(stock)[-1L]) empty[[key]][] <- 0
empty$deep[2, 7] <- 100
run <- baseline_project(ctx, empty, fixed[1])
hatch <- 100*(v$H*dose(12))^(1/7)
stopifnot(abs(run$trace$living[2]-hatch) < 1e-10,
          sum(run$last$fish[c(1,3),]) == 0, run$trace$n_capsules[2] == 0)
empty$deep[] <- 0
empty$fish[1,48] <- 100
trial <- path[1]
trial[[1]]$transition[] <- 0
trial[[1]]$transition[,3] <- 1
trial[[1]]$juv_surv_th <- .2
trial[[1]]$juv_surv_wha <- .8
run <- baseline_project(ctx, empty, trial)
expect <- 100*f$p_surv[4]^(1/12)*.2
stopifnot(abs(run$last$fish[3,49]-expect) < 1e-10,
          abs(run$last$mature[3,49]-expect*f$p_mature[5]) < 1e-10,
          abs(run$last$upper[3,1]-expect*f$p_mature[5]*v$b*v$E*(1-p$egg_depth_deep_share)) < 1e-10,
          run$trace$young[2] == 0, run$trace$hatched[2] == 0)
set.seed(39052L)
prior <- .Random.seed
baseline_checkpoint(case, 62700L)
stopifnot(identical(prior, .Random.seed))
cat("Depth-specific renewal, deposition, birthday, movement and restored RNG checks passed.\n")
