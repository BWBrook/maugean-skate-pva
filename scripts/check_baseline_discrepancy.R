# Follow-up to the unusually large month-seven discrepancy. Keep the
# original runs intact. New, non-overlapping replicate and rounding seeds.
source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_restart.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--write", "--rerun", "--serial")))
write <- "--write" %in% args
run <- write || "--rerun" %in% args
workers <- if ("--serial" %in% args || .Platform$OS.type == "windows") 1L else 2L

# At month seven no recruit can be mature. In these two HX examples,
# survival after the boundary depends only on age, sex and residual fishing.
# Conditional on the rounded inventory this count is a sum of independent
# Bernoulli variates with probabilities obtained from life-table entries.
mature_moments <- function(case) {
  x <- case$ctx
  d <- case$jan$population
  fish <- d$mass * 800/case$jan$free
  stopifnot(case$history$key$hyp == "HX", x$tau == 7L)
  pr <- as.numeric(d$mature)
  surv <- rep(1, nrow(d))
  for (j in 1:7) {
    age <- d$age_months + j
    entry <- pmin((age-1L)%/%12L + 1L, nrow(x$schedule$female))
    rate <- ifelse(d$sex == "F", x$schedule$female$p_surv[entry],
                   x$schedule$male$p_surv[entry])
    surv <- surv*(rate*(1-x$bundle$params$gillnet_mort_post2024))^(1/12)
    k <- which(age %% 12L == 0L & age <= 12L*x$schedule$params$max_age)
    a <- age[k]%/%12L + 1L
    hazard <- ifelse(d$sex[k] == "F", x$schedule$female$p_mature_hazard[a],
                     x$schedule$male$p_mature_hazard[a])
    pr[k] <- pr[k] + (1-pr[k])*hazard
  }
  p <- surv * pr
  # Integrate exactly over a single systematic rounding origin. The
  # breakpoints of floor(cumulative count + u) partition the unit interval.
  end <- c(0, cumsum(fish))
  breaks <- sort(unique(c(0, 1, ceiling(end) - end)))
  widths <- diff(breaks)
  means <- vapply(head(breaks, -1L) + widths/2, function(u)
    sum(p * diff(floor(end+u))), numeric(1))
  mu <- sum(fish*p)
  stopifnot(abs(sum(widths*means)-mu) < 1e-9)
  demographic <- sum(fish*p*(1-p))
  rounding <- sum(widths * (means-mu)^2)
  c(mu = mu, demographic = demographic, rounding = rounding, sd = sqrt(demographic+rounding))
}
ctx <- baseline_context()
panels <- baseline_panels(ctx)
old <- read.csv(file.path(baseline_dir, "individuals.csv"))
if (!run) stored <- read.csv(file.path(baseline_dir, "extra-draws.csv"))
samples <- moments <- list()
for (i in 0:1) {
  a <- baseline_restart_case(ctx, panels, "HX", i)
  setup <- baseline_individual_inputs(a)
  target <- baseline_individual_targets(a)
  exact <- mature_moments(a)
  stopifnot(abs(target$mature_n[8]-exact["mu"]) < 1e-9)
  seeds <- 400000L + 1000L*i + seq_len(512L)
  one <- function(seed) {
    y <- v1_handoff_run(setup, 800L, seed)
    data.frame(case = a$code, seed, y[8L, c("month", "mature_n", "marked", "wha")])
  }
  if (run) {
    extra <- do.call(rbind, parallel::mclapply(seeds, one, mc.cores = workers, mc.set.seed = FALSE))
  } else extra <- stored[stored$case == a$code, ]
  stopifnot(all(extra[1, ] == one(seeds[1])), identical(extra$seed, seeds),
            all(extra$month == 7L), !any(extra$seed %in% old$seed))
  samples[[i+1L]] <- extra
  for (which in c("original","extra")) {
    w <- if (which == "original") old[old$case == a$code & old$month == 7L, ] else extra
    se <- exact["sd"]/sqrt(nrow(w))
    moments[[length(moments)+1L]] <- data.frame(case = a$code, batch = which, n = nrow(w),
      t(exact), mean_mature = mean(w$mature_n), observed_mcse = sd(w$mature_n)/sqrt(nrow(w)),
      exact_mcse = se, z_exact = (mean(w$mature_n)-exact["mu"])/se,
      marked_target = target$marked[8L], mean_marked = mean(w$marked),
      marked_mcse = sd(w$marked)/sqrt(nrow(w)),
      wha_target = target$wha[8L], mean_wha = mean(w$wha), wha_mcse = sd(w$wha)/sqrt(nrow(w)))
  }
}
z <- do.call(rbind, moments)
baseline_table(do.call(rbind, samples), "extra-draws", write, tol = 0)
baseline_table(z, "extra-checks", write)
print(z, digits = 5, row.names = FALSE)
