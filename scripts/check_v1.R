# Self-contained assertions for source inputs, calendar and inference.
# Independent of all saved output CSVs. Sourcing this file defines checks
# only, for re-use by the longer V0 integration suite.

v1_lock_check <- function() {
  aux <- read.csv("data/historical-auxiliary-targets.csv")
  wanted <- paste0("ckmr_adult_", c("n","trend","surv"), "_2014_2024")
  x <- aux[startsWith(aux$target_id, "ckmr_"), ]
  stopifnot(identical(sort(x$target_id), sort(wanted)),
            all(x$status == "LOCKED_OUT_OF_SAMPLE"),
            all(x$cv_fold_scope == "locked_out_of_sample_post_v1"),
            all(is.na(x[c("observed_value","lower_bound","upper_bound")])))
  invisible(TRUE)
}

v1_check_sources <- function(ctx) {
  v1_lock_check()
  aux <- read.csv("data/historical-auxiliary-targets.csv")
  a <- aux[aux$target_id == "n_2014_chao_mth", ]
  stopifnot(nrow(a) == 1L, a$observed_value == ctx$bundle$params$n0_2014_free_swimming,
            all(c(a$lower_bound, a$upper_bound) == v1_limits(ctx, "n0_2014_free_swimming")))
  s <- v1_read_surveys()
  # The prefix adapter may be given a file that ends at the training
  # boundary or has unusable survey data beyond it.
  path <- tempfile(fileext=".csv")
  on.exit(unlink(path))
  lines <- readLines("data/historical-observations.csv")
  writeLines(c(lines[1:4], "bad,data,after,the,split"),path)
  stopifnot(identical(s[.V1_TRAIN,],v1_read_surveys(path,train_only=TRUE)))
  app <- subset(read.csv("data/historical-appendix1.csv"), role == "sensitivity")
  stopifnot(identical(app$year,s$year), identical(app$total_caught,s$raw),
            identical(app$length_sample_n,s$measured),
            identical(app$deployments,ctx$survey_eff$all_deployments_app1),
            identical(app$ge600+app$lt600-app$length_sample_n,c(-5L,0L,-1L,0L,1L,0L)))
  obs <- read.csv("data/historical-observations.csv")
  bins <- read.csv("data/historical-length-bins.csv")
  unplaced <- bins[is.na(bins$bin_centre_mm), ]
  stopifnot(all(s$raw == s$focal + obs$other_n_fig8),
            all(s$measured == obs$female_n_fig2 + obs$male_n_fig2),
            all(s$year == ctx$survey_eff$year),
            all(obs$net_deployments == ctx$survey_eff$cpue_deployments),
            all(obs$mean_soak_hours == ctx$survey_eff$mean_soak_hours),
            identical(unplaced$year, c(2014L,2025L)), all(unplaced$sex == "M"),
            identical(unplaced$count, c(9L,18L)))
  for (i in seq_len(nrow(s))) {
    sub <- bins[bins$year == s$year[i], ]
    mm <- sub$bin_centre_mm
    stopifnot(sum(sub$count[sub$sex == "F"]) == obs$female_n_fig2[i],
              sum(sub$count[sub$sex == "M"]) == obs$male_n_fig2[i],
              sum(sub$count[!is.na(mm) & mm < 600]) <= s$juvenile[i],
              sum(sub$count[is.na(mm) | mm <= 600]) >= s$juvenile[i])
  }
  x <- read.csv("data/telemetry-2019-individuals.csv")
  ct <- v1_telemetry_counts(x)
  stopifnot(identical(as.Date(x$release_date), .v1_tag_dates),
            identical(ct$failures, c(0L,0L,1L,3L,0L,4L,1L,1L,1L,0L,0L,0L)),
            sum(ct$alive_days) == sum(as.Date(x$end_date) - as.Date(x$release_date)))
  # A last-live date at a month boundary must put the death in the next month.
  toy <- data.frame(release_date = "2018-11-30", end_date = "2018-12-31", fate = "dead")
  ls <- -(1:12)/10000
  stopifnot(abs(telemetry_event_time_loglik(toy, exp(ls*.v1_days)) -
                  (31*ls[2] + log(-expm1(ls[3])))) < 1e-11)
  y <- v1_project(ctx)$tel
  set.seed(360L)
  dates <- simulate_v1_telemetry(y, .28, TRUE)
  set.seed(360L)
  stopifnot(isTRUE(all.equal(v1_telemetry_counts(dates), simulate_v1_telemetry(y, .28))))
  sprintf("Fig2 6/6 sex totals, Fig8 focal counts, 8+3 deaths, %d alive days, 3 CKMR locks",
          sum(ct$alive_days))
}

v1_check_projection <- function(ctx) {
  p <- ctx$bundle$params
  # Check a genuinely stressed trajectory, rather than only the benign eigenvalue.
  z <- v1_project(ctx, egg_half = p$do_egg_half_surv_pct, juv_half = p$v1_juv_half_pct,
                  excess = .36, move = .08, pulse = 1.5, trace = TRUE)
  h <- z$history
  prev <- c(sum(ctx$egg0), head(h[, "capsules"], -1L))
  residual <- prev + h[, "laid"] - h[, "hatched"] - h[, "egg_loss"] - h[, "capsules"]
  em <- v1_egg_multipliers(ctx, p$do_egg_half_surv_pct)
  err <- vapply(seq_len(ctx$forcing$n_months), function(i) {
    a <- compute_do_survival_multipliers(ctx$forcing$do_pct[i, , ], 15, p, 1/12, ctx$tau)
    max(abs(a$egg_deep - em$deep[i, ]), abs(a$egg_shallow - em$mid[i, ]))
  }, numeric(1))
  ann <- z$annual
  surv <- ann[1:10,"survivors"]/ann[1:10,"mature"]
  stopifnot(max(err) < 1e-12, max(abs(residual)) < 1e-10, all(h[, "egg_loss"] >= 0),
            all(ann[, "female"] <= ann[, "mature"]), all(ann[, "mature"] <= ann[, "all"]),
            all(surv > 0 & surv < 1), is.na(ann[11, "survivors"]),
            abs(prod(z$tel) - surv[5]) < 1e-12)
  # Under homogeneous, benign conditions egg survival after the initial
  # queue clears is exactly H applied to oviposition tau months earlier.
  b <- v1_project(ctx, trace = TRUE)$history
  stopifnot(max(abs(tail(b[, "hatched"], -ctx$tau) -
                      head(b[, "laid"], -ctx$tau)*p$egg_hatch_surv_benign)) < 1e-10)
  x <- v1_predict(ctx, v1_point(ctx, "HE"))
  a <- v1_scale(x, 3177, .12, "all")
  g <- v1_scale(x, 3177, .12, "gear")
  dbl <- v1_scale(x, 6354, .12, "all")
  stopifnot(g$n2014_all > a$n2014_all, abs(dbl$q0*2 - a$q0) < 1e-12,
            identical(dbl$expected_rate, g$expected_rate),
            identical(g$expected_rate, a$expected_rate))
  sprintf("%d months, capsule residual %.2g, IBM egg error %.2g, marked cohort reconciled",
          nrow(h), max(abs(residual)), max(err))
}

v1_check_inference <- function(ctx) {
  cfg <- v1_obs_config(ctx)
  libs <- lapply(v1_libraries(ctx, small = TRUE), v1_cache, nq = 25L)
  # Compare independent single projections with cached rows covering each
  # mechanism and compare scalar PMFs with integrated grid likelihoods.
  err <- 0
  for (lib in libs) for (i in unique(c(1L, ceiling(nrow(lib$z)/2), nrow(lib$z)))) {
    x <- v1_row(lib, i)
    y <- v1_predict(ctx, lib$z[i, ])
    stopifnot(isTRUE(all.equal(x, y[names(x)], tolerance = 1e-11)))
    err <- max(err, abs(unlist(x) - unlist(y[names(x)])), na.rm = TRUE)
  }
  d <- v1_draw(ctx, v1_predict(ctx, v1_point(ctx, "HE", egg_half = 38)), .12, cfg, seed = 932L)
  tr <- v1_train(libs, d)
  # Replace *every* withheld outcome, including both denominators.
  other <- d
  other$survey[.V1_TEST, -1] <- 0L
  stopifnot(identical(tr, v1_train(libs, other)), is.null(v1_fold(d,"test")$tel),
            is.null(v1_fold(d,"test")$chao))
  lib <- libs$HJ
  k <- cfg$size
  s <- d$survey
  ll <- function(i, rate) {
    p <- v1_row(lib, i)
    a <- p$wha*cfg$phi
    b <- cfg$phi-a
    sum(dnbinom(s$count, size = k, mu = rate*lib$mu[i, ], log = TRUE)) +
      sum(dbinom(s$juvenile, s$measured, p$juvenile, log = TRUE)) +
      sum(lchoose(s$focal,s$wha) + lbeta(a+s$wha,b+s$focal-s$wha)-lbeta(a,b)) +
      sum(d$tel$alive_days*log(p$tel)/.v1_days + d$tel$failures*log1p(-p$tel^(1/.v1_days)))
  }
  rates <- lib$quadrature$rate
  scalar <- outer(seq_len(nrow(lib$z)), rates, Vectorize(ll))
  post <- v1_posterior(lib, d)
  exact <- max(scalar) + log(mean(exp(scalar-max(scalar))))
  stopifnot(abs(exact-post$log_ev) < 1e-9, abs(sum(post$joint)-1) < 1e-12)
  opt <- vapply(seq_len(nrow(lib$z)), function(i) {
    optimize(function(a) ll(i, a), lib$rate_bounds, maximum = TRUE, tol = 1e-10)$objective
  }, numeric(1))
  profile <- v1_profile(lib, d)
  # The old single start could miss a disconnected optimum. Reversing
  # all grid rows must leave the maximum and the evidence unchanged.
  revlib <- v1_cache(v1_library(ctx, "HJ", grid = lib$z[nrow(lib$z):1, ]), nq = length(rates))
  stopifnot(abs(profile$loglik - max(opt)) < 1e-8,
            abs(profile$loglik - v1_profile(revlib, d)$loglik) < 1e-9,
            abs(post$log_ev - v1_posterior(revlib, d)$log_ev) < 1e-9)
  boot <- v1_bootstrap(ctx, lib, d, B = 9L, seed = 55512L)
  set.seed(55512L)
  draws <- replicate(9L, v1_profile(lib, v1_draw(ctx, v1_row(lib, profile$i), profile$rate, cfg))$stat)
  stopifnot(max(abs(draws-colSums(boot$draws))) < 1e-12,
            boot$p == (1 + sum(draws >= profile$stat))/10)
  pred <- v1_predictive(libs[[tr$winner]], tr$fits[[tr$winner]], v1_fold(d, "test"), 6022L)
  stopifnot(nrow(pred) == 9L, !anyNA(pred))
  sprintf("7 models, projection error %.2g, log evidence error %.2g, zero leakage, 9/9 refits",
          err, abs(exact-post$log_ev))
}

if (sys.nframe() == 0L) {
  source("scripts/v1_setup.R")
  ctx <- v1_context()
  cat(v1_check_sources(ctx), v1_check_projection(ctx), v1_check_inference(ctx), sep = "\n")
}
