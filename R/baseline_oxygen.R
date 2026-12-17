# Calendar-matched, out-of-year checks of monthly exposure sequences.
# No animal response is used here. One sampling unit is a whole test year.
baseline_panels <- function(ctx) {
  f <- ctx$forcing
  at <- f$year %in% 2012:2023
  month <- format(f$dates[at], "%Y-%m")
  all <- f$do_pct[at, , , drop = FALSE]
  dimnames(all)[[1]] <- month
  meta <- read.csv("data/historical-forcing-monthly-2011-2025.csv")
  obs <- subset(meta, year %in% 2012:2023 & zone %in% .V1_ZONES)
  stopifnot(nrow(obs) == length(all), all(obs$primary_sat_source == "direct_sonde_odosat_aug2024"),
            !anyNA(all), all(all >= 0), all(f$mhop_tpd[at] == 0))
  pair <- v1_profile_panels(ctx, read.csv("docs/evidence/v1-oxygen/matched-profiles.csv"))
  common <- month[substr(month, 1, 4) >= "2014"]
  x <- list(direct = all, common = pair$original[common, , , drop = FALSE],
            matched = pair$month_layers[common, , , drop = FALSE])
  stopifnot(identical(dimnames(x$matched), dimnames(x$common)),
            identical(x$common, all[common, , 2:3]), !anyNA(x$matched))
  x
}

# For independent calendar-month draws, the chance of seeing a run long
# enough is available without simulating years. Each row k retains the mass
# still below a run of length k, indexed by current trailing length 0..k-1.
baseline_spell_prob <- function(p) {
  n <- length(p)
  stopifnot(n > 0L, all(is.finite(p)), all(p >= 0 & p <= 1))
  mass <- matrix(0, n, n)
  mass[, 1] <- 1
  for (q in p) {
    reset <- rowSums(mass)*(1-q)
    if (n > 1L) mass[, -1] <- mass[, -n, drop = FALSE]*q
    mass[, 1] <- reset
    mass[upper.tri(mass)] <- 0
  }
  pmax(0, pmin(1, 1-rowSums(mass)))
}

baseline_longest <- function(low) {
  a <- rle(as.logical(low))
  max(c(0, a$lengths[a$values]))
}

baseline_spell_check <- function() {
  # Enumerate every binary year as a separate check of the recursion.
  j <- as.matrix(expand.grid(rep(list(0:1), 12L)))
  longest <- apply(j, 1L, baseline_longest)
  for (pr in list(seq(0, 1, length.out = 12L), rep(.36, 12), rep(0, 12),
                  rep(1, 12), rep(c(0, .2, 1), 4))) {
    weights <- apply(j, 1, function(v) prod(ifelse(v == 1, pr, 1-pr)))
    brute <- colSums(weights * outer(longest, 1:12, ">="))
    stopifnot(abs(sum(weights)-1) < 1e-12, max(abs(brute-baseline_spell_prob(pr))) < 1e-11)
  }
  invisible(TRUE)
}

# Training rows are complete years. Shuffling preserves the full vector
# within a month. Thus this recurrence also works for a spatial median.
baseline_oxygen_predict <- function(train, threshold) {
  stopifnot(ncol(train) == 12L, nrow(train) >= 4L, !anyNA(train), is.finite(threshold))
  med <- apply(train, 2L, median)
  low <- train < threshold
  pr <- colMeans(low)
  long <- apply(low, 1L, baseline_longest)
  exceed <- rbind(block = colMeans(outer(long, 1:12, ">=")),
                  shuffle = baseline_spell_prob(pr),
                  median = as.numeric(baseline_longest(med < threshold) >= 1:12))
  # Mean absolute one-month change in saturation (percentage points).
  # For the null take every possible pairing, with replacement.
  jump <- c(block = mean(abs(train[, -1] - train[, -12])),
            shuffle = mean(vapply(1:11, function(k)
              mean(abs(outer(train[, k], train[, k+1L], "-"))), numeric(1))),
            median = mean(abs(diff(med))))
  stopifnot(all(exceed >= 0), all(exceed <= 1),
            all(apply(exceed, 1, function(v) all(diff(v) <= 1e-12))))
  list(exceed = exceed, jump = jump, monthly = pr, med = med)
}

baseline_oxygen_score <- function(train, observed, threshold) {
  x <- baseline_oxygen_predict(train, threshold)
  y <- observed < threshold
  L <- baseline_longest(y)
  ref <- as.numeric(L >= 1:12)
  crps <- rowSums(sweep(x$exceed, 2, ref, "-")^2)
  est <- rowSums(x$exceed)
  # The median path is deterministic, so its spell score must equal absolute error.
  stopifnot(abs(crps[3] - abs(est[3]-L)) < 1e-10)
  c(longest = L, setNames(est, paste0("length_", names(est))),
    setNames(crps, paste0("score_", names(crps))),
    jump_obs = mean(abs(diff(observed))), setNames(x$jump, paste0("jump_", names(x$jump))),
    brier_both = mean((x$monthly-y)^2), brier_median = mean(((x$med < threshold)-y)^2))
}

baseline_folds <- function(panel, calendar) {
  ids <- dimnames(panel)[[1]]
  d <- as.Date(paste0(ids, "-01"))
  stopifnot(identical(d, seq(min(d), max(d), by = "month")), calendar %in% c("Jan", "Jul"))
  year <- as.integer(format(d, "%Y"))
  month <- as.integer(format(d, "%m"))
  if (calendar == "Jul") year <- year + (month >= 7L)
  at <- split(seq_along(year), year)
  at <- at[lengths(at) == 12L]
  stopifnot(all(vapply(at, function(ix)
    all(month[ix] == if (calendar == "Jan") 1:12 else c(7:12, 1:6)), logical(1))))
  at
}

baseline_oxygen_folds <- function(panel, name, calendar) {
  at <- baseline_folds(panel, calendar)
  years <- as.integer(names(at))
  rows <- list()
  for (layer in dimnames(panel)[[3]]) {
    zone_series <- panel[, , layer]
    zone_series <- cbind(zone_series, two_of_three = apply(zone_series, 1L, median))
    for (zone in colnames(zone_series)) {
      y <- t(vapply(at, function(ix) unname(zone_series[ix, zone]), numeric(12)))
      for (rule in c("leave_one", "past_only")) {
        for (i in seq_along(years)) {
          train <- if (rule == "past_only") which(years < years[i]) else which(years != years[i])
          if (length(train) < 4L) next
          stopifnot(!i %in% train, !any(unlist(at[train]) %in% at[[i]]),
                    rule != "past_only" || all(years[train] < years[i]))
          for (cut in c(40, 30)) {
            score <- baseline_oxygen_score(y[train, , drop = FALSE], y[i, ], cut)
            rows[[length(rows)+1L]] <- data.frame(panel = name, calendar, layer, zone, rule,
              threshold = cut, end_year = years[i], training_years = length(train), t(score))
          }
        }
      }
    }
  }
  do.call(rbind, rows)
}

baseline_oxygen_summary <- function(z) {
  z$scope <- ifelse(z$zone == "two_of_three", "two_of_three", "zone_average")
  keys <- c("panel", "calendar", "rule", "threshold", "layer", "scope")
  groups <- split(z, interaction(z[keys], drop = TRUE, lex.order = TRUE))
  rows <- lapply(groups, function(a) {
    # Compare methods after averaging over zones within a withheld year.
    annual <- tapply(a$score_block-a$score_shuffle, a$end_year, mean)
    jump <- function(col) mean(abs(a[[col]]-a$jump_obs))
    data.frame(a[1, keys], years = length(annual), observed = mean(a$longest),
      expected_block = mean(a$length_block), expected_shuffle = mean(a$length_shuffle),
      crps_block = mean(a$score_block), crps_shuffle = mean(a$score_shuffle),
      crps_median = mean(a$score_median), difference = mean(annual),
      better = sum(annual < -1e-10), worse = sum(annual > 1e-10),
      tied = sum(abs(annual) <= 1e-10), observed_jump = mean(a$jump_obs),
      predicted_jump_block = mean(a$jump_block), predicted_jump_shuffle = mean(a$jump_shuffle),
      jump_mae_block = jump("jump_block"), jump_mae_shuffle = jump("jump_shuffle"),
      jump_mae_median = jump("jump_median"), brier_both = mean(a$brier_both),
      brier_median = mean(a$brier_median))
  })
  do.call(rbind, rows)
}
