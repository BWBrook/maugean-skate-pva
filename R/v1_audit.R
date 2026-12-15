# Reusable validation procedures. All observations for these experiments
# are generated here. No public catch or telemetry outcome files are read.

v1_cases <- function(ctx, joint = FALSE) {
  point <- function(...) v1_point(ctx, ...)
  cfg <- function(...) v1_obs_config(ctx, ...)
  case <- function(z, config = cfg(), end = 4L) {
    list(z = z, pred = v1_predict(ctx, z, config, end), cfg = config,
         rate = ctx$bundle$params$v1_cpue_anchor, window_end = end)
  }
  # Off-grid reference effects from the first recovery study, with HX
  # admitting a nontrivial hatch pulse. All cases have the same expected
  # initial catch rate, preventing scale differences driving recovery.
  out <- list(
    H0 = case(point("H0")),
    HE = case(point("HE", egg_half = 38)),
    HJ = case(point("HJ", juv_half = 36)),
    HA = case(point("HA", excess = .39)),
    HM = case(point("HM")),
    HQ = case(point("HQ")),
    HX = case(point("HX", egg_half = 38, excess = .39, pulse = 2)),
    retention580 = case(point("H0", l50 = 580)),
    retention600 = case(point("H0", l50 = 600)),
    steep = case(point("H0", l50 = 600), cfg(slope = .045)),
    weak_egg = case(point("HE")),
    weak_juvenile = case(point("HJ")),
    size_availability = case(point("HQ", q_small = .80)),
    correlated = case(point("HJ", juv_half = 36), cfg(coupling = TRUE)),
    effort = case(point("H0"), cfg(site_ratio = 2)),
    noisy_sites = case(point("H0"), cfg(site_precision = 5)),
    noisy_counts = case(point("H0"), cfg(count_size = 2)),
    july = case(point("HA", excess = .39), end = 7L),
    reverse = case(point("HM", move = -.12)),
    mix = case(point("HX", egg_half = 34, excess = .28, pulse = 1.65,
                     l50 = 584, q_spring = -.55, q_small = .45, move = .09),
               cfg(slope = .035, site_ratio = 1.3, coupling = TRUE), end = 7L)
  )
  # A separate set of correctly specified, on-grid nulls for calibration.
  on <- list(H0 = point("H0"), HE = point("HE", egg_half = 37.5),
             HJ = point("HJ", juv_half = 37), HA = point("HA", excess = .425),
             HM = point("HM"), HQ = point("HQ", q_do = 1.125, q_spring = 5/6),
             HX = point("HX", egg_half = 40, excess = .34, q_spring = 5/6, pulse = 2))
  if (joint) {
    flat <- function(h) {
      z <- out[[h]]$z
      z$replacement <- 1
      case(z)
    }
    flat_cases <- setNames(lapply(.V1_HYPOTHESES, flat), paste0("flat_", .V1_HYPOTHESES))
    out <- c(out, flat_cases)
    # A fresh, intermediate slope and retention midpoint not used as grid points.
    out$steep_repeat <- case(point("H0", l50 = 594), cfg(slope = .0425))
  }
  c(out, setNames(lapply(on, case), paste0("null_", names(on))))
}

v1_slopes <- function(ctx) {
  b <- v1_limits(ctx, "cpue_selectivity_slope")
  seq(b[1], b[2], length.out = 9L)
}

v1_rep <- function(ctx, gen, seed) v1_draw(ctx, gen$pred, gen$rate, gen$cfg, seed = seed)

# Training and test are physically different input objects. The prospective
# forecasts are final before the full-sample posterior is computed. Evidence
# increments give a proper joint holdout log score conditional on design.
v1_recover <- function(ctx, libs, gen, seed, draws = 4096L, d = v1_rep(ctx, gen, seed),
                       mixture = FALSE) {
  tr <- v1_train(libs, d)
  test <- v1_fold(d, "test")
  true <- gen$z$hyp
  check <- function(h) {
    v <- v1_predictive(libs[[h]], tr$fits[[h]], test, seed + 10000000L, n = draws)
    vapply(c("count", "juvenile", "wha"), function(m) mean(v$covered[v$measure == m]), numeric(1))
  }
  selected <- check(tr$winner)
  oracle <- if (tr$winner == true) selected else check(true)
  if (mixture) mix_int <- v1_mixture(libs, tr, test, seed + 11000000L, n = draws)
  d_full <- v1_fold(d, "full")
  fit <- lapply(libs, v1_posterior, d = d_full, retain = FALSE)
  lev <- vapply(fit, function(f) f$log_ev, numeric(1))
  winner <- names(which.max(lev))
  p <- v1_softmax(lev)
  held <- lev - tr$log_ev
  # This expression is the log predictive density of the training mixture.
  log_mix <- function(x) max(x) + log(sum(exp(x-max(x))))
  mix <- log_mix(lev) - log_mix(tr$log_ev)
  summary <- data.frame(seed, truth = true, train = tr$winner, full = winner,
                        pr_train = unname(tr$model_prob[true]), pr_full = unname(p[true]),
                        score_select = unname(held[tr$winner]), score_oracle = unname(held[true]),
                        score_mix = mix, score_null = unname(held["H0"]))
  for (m in names(selected)) {
    summary[[paste0("selected_", m)]] <- selected[[m]]
    summary[[paste0("oracle_", m)]] <- oracle[[m]]
    if (mixture) summary[[paste0("mixture_", m)]] <- mean(mix_int$covered[mix_int$measure == m])
  }
  v <- libs[[true]]$z
  w <- fit[[true]]$weights
  params <- do.call(rbind, lapply(setdiff(names(v), "hyp"), function(nm) {
    x <- v[[nm]]
    if (length(unique(x)) < 2L) return(NULL)
    a <- switch(nm, slope = gen$cfg$slope, replacement = gen$z$replacement %||% 0,
                gen$z[[nm]])
    qu <- v1_quantile(x, w, c(.025, .975))
    data.frame(name = nm, true = a, mean = sum(w*x), lo = qu[1], hi = qu[2],
               outside = a < qu[1] || a > qu[2], boundary = sum(w[x == min(x) | x == max(x)]))
  }))
  list(summary = summary, params = params,
       scores = data.frame(hyp = names(lev), train = tr$log_ev, full = lev, held_out = held,
                           pr_train = tr$model_prob, pr_full = p, row.names = NULL))
}

v1_null_test <- function(ctx, lib, gen, seed, B) {
  d <- v1_rep(ctx, gen, seed)
  x <- v1_bootstrap(ctx, lib, d, B, seed + 20000000L)
  data.frame(seed, hyp = lib$hyp, B, p = x$p, reject = x$p < .05,
             obs = x$fitted$stat, count_p = x$p_components[1],
             juvenile_p = x$p_components[2], site_p = x$p_components[3],
             telemetry_p = x$p_components[4])
}

# Repeatable process-level parallelism. Every task sets its own seed.
v1_map <- function(tasks, f, workers) {
  stopifnot(is.finite(workers), workers >= 1L)
  if (workers == 1L) return(lapply(tasks, f))
  if (.Platform$OS.type == "windows") stop("Use --workers=1 on Windows")
  out <- parallel::mclapply(tasks, f, mc.cores = workers, mc.set.seed = FALSE)
  bad <- which(vapply(out, function(x) is.null(x) || inherits(x, "try-error"), logical(1)))
  if (length(bad)) stop("Worker failure at task ",bad[1],". ",paste(out[[bad[1]]],collapse=" "))
  out
}

v1_prop <- function(x) {
  n <- length(x)
  ci <- binom.test(sum(x), n)$conf.int
  data.frame(n, successes = sum(x), estimate = mean(x), mcse = sqrt(mean(x)*(1-mean(x))/n),
             lo = ci[1], hi = ci[2])
}

v1_group <- function(x, by, f) {
  key <- do.call(interaction, c(x[by], list(drop = TRUE, lex.order = TRUE)))
  out <- do.call(rbind, lapply(split(x, key), function(d) {
    y <- f(d)
    cbind(d[rep(1, nrow(y)), by, drop = FALSE], y, row.names = NULL)
  }))
  rownames(out) <- NULL
  out
}

v1_summarise_recovery <- function(x) {
  cols <- c("pr_train","pr_full","score_select","score_oracle","score_mix","score_null",
            "selected_count","selected_juvenile","selected_wha","oracle_count","oracle_juvenile","oracle_wha")
  cols <- c(cols, grep("^mixture_", names(x), value = TRUE))
  conf <- v1_group(x, c("case","method","truth"), function(d) {
    do.call(rbind, lapply(c("train","full"), function(stage) {
      frac <- vapply(.V1_HYPOTHESES, function(h) mean(d[[stage]] == h), numeric(1))
      data.frame(stage = stage, v1_prop(d[[stage]] == d$truth), t(frac))
    }))
  })
  pred <- v1_group(x, c("case","method","truth"), function(d) {
    d$gain_over_null <- d$score_mix - d$score_null
    d$gain_over_selected <- d$score_mix - d$score_select
    keep <- c(cols, "gain_over_null", "gain_over_selected")
    data.frame(metric = keep, mean = vapply(d[keep], mean, numeric(1)),
               mcse = vapply(d[keep], sd, numeric(1))/sqrt(nrow(d)), n = nrow(d))
  })
  list(confusion = conf, predictive = pred)
}

v1_summarise_params <- function(x) {
  v1_group(x, c("case","method","name"), function(d) {
    data.frame(n = nrow(d), truth = d$true[1], bias = mean(d$mean - d$true),
               rmse = sqrt(mean((d$mean - d$true)^2)), coverage = mean(!d$outside),
               edge_mass = mean(d$boundary), mean_width = mean(d$hi - d$lo))
  })
}

# Extremes of expectations across the entire declared grid. The observed
# table is not an argument to the support check.
v1_support <- function(libs) {
  do.call(rbind, lapply(libs, function(lib) {
    p <- lib$pred
    measures <- list(juvenile = p$juvenile, wha_focal = p$wha,
                     relative_rate = p$vulnerable / p$vulnerable[, 1], female = p$female)
    do.call(rbind, lapply(names(measures), function(key) {
      m <- measures[[key]]
      data.frame(hyp = lib$hyp, measure = key, year = .V1_YEARS,
                 lower = apply(m, 2, min), upper = apply(m, 2, max))
    }))
  }))
}
