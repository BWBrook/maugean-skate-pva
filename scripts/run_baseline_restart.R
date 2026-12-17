source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_restart.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--write", "--rerun", "--serial")))
write <- "--write" %in% args
run <- write || "--rerun" %in% args
workers <- if ("--serial" %in% args || .Platform$OS.type == "windows") 1L else 2L
ctx <- baseline_context()
panels <- baseline_panels(ctx)
cases <- expand.grid(hyp = c("H0","HE","HJ","HA","HM","HX"), replacement = 0:1,
                     stringsAsFactors = FALSE)
if (!run) stored <- read.csv(file.path(baseline_dir, "individuals.csv"))
times <- c(1L, 7L, 10L, 12L)
calc <- function(i) {
  case <- baseline_restart_case(ctx, panels, cases$hyp[i], cases$replacement[i])
  case_id <- case$code
  message("Calendar and individual checks for ", case_id)
  history <- baseline_check_history(case)
  baseline_checkpoint(case, 83000L+i)
  s <- baseline_individual_inputs(case)
  ref <- baseline_individual_targets(case)
  seeds <- 150000L + 100L*i + seq_len(64L)
  replicate_one <- function(seed) {
    r <- v1_handoff_run(s, 800L, seed)
    stopifnot(identical(r$month, 0:12), all(diff(r$marked) <= 0),
              all(diff(r$laid) >= 0), all(diff(r$hatched) >= 0))
    data.frame(case = case_id, seed, r[r$month %in% times, ])
  }
  first <- replicate_one(seeds[1L])
  if (run) {
    samples <- parallel::mclapply(seeds, replicate_one, mc.cores = workers, mc.set.seed = FALSE)
    stopifnot(all(vapply(samples, is.data.frame, logical(1))), identical(samples[[1]], first))
    obs <- do.call(rbind, samples)
  } else obs <- stored[stored$case == case_id, ]
  stopifnot(identical(names(obs), names(first)), all(head(obs, 4) == first),
            all(obs$month == rep(times, length(seeds))), all(obs$seed == rep(seeds, each = 4L)),
            nrow(obs) == 256L, all(obs$marked <= obs$mature_n), all(obs$females <= obs$mature_n),
            all(obs$mature_n <= obs$living), all(obs$young <= obs$living))
  tests <- do.call(rbind, lapply(times, function(time) {
    z <- obs[obs$month == time, names(ref)[-1L]]
    target <- unlist(ref[ref$month == time, -1L], use.names = FALSE)
    estimate <- colMeans(z)
    se <- vapply(z, sd, numeric(1))/sqrt(nrow(z))
    stopifnot(all(se > 0 | abs(estimate-target) < 1e-8))
    data.frame(case = case_id, month = time, quantity = names(z), target,
               estimate, mcse = se, z_score = ifelse(se > 0, (estimate-target)/se, 0))
  }))
  list(history = history, obs = obs, tests = tests)
}
z <- lapply(seq_len(nrow(cases)), calc)
bind <- function(key) do.call(rbind, lapply(z, "[[", key))
tests <- bind("tests")
print(tests[which.max(abs(tests$z_score)), ], row.names = FALSE)
if (any(abs(tests$z_score) > 4.5)) stop("Investigate discrepancies above the design threshold")
baseline_table(bind("history"), "calendar", write, tol = 1e-10)
baseline_table(bind("obs"), "individuals", write, tol = 0)
baseline_table(tests, "individual-checks", write)
