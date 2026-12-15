# Auxiliary source summaries and model predictions for inspection. None of
# these functions contributes a likelihood term or adjusts the prior grid.

v1_timing <- function(ctx, timing = c("central", "early", "late")) {
  timing <- match.arg(timing)
  if (timing == "central") return(ctx)
  eff <- ctx$survey_eff
  # All observations are in the survey's calendar year. The documented
  # August-October restriction in 2024 stays fixed.
  picks <- if (timing == "early") c(1,3,6,9) else c(2,5,8,11)
  for (i in which(eff$year != 2024L)) {
    mm <- picks[(5L-eff$seasons_sampled[i]):4L]
    eff$survey_months_proxy[i] <- paste(mm, collapse = ";")
  }
  .build_v1_static_context(ctx$bundle, ctx$forcing, effort = eff,
                           maturity_col = ctx$maturity_col, longevity_mode = ctx$longevity_mode,
                           acute_tl = ctx$acute_tl, gill_tl = ctx$gill_tl)
}

v1_contrasts <- function(p) {
  sw <- p$spring_winter
  w <- p$wha / (1-p$wha)
  j <- p$juvenile / (1-p$juvenile)
  cbind(sw_2022 = sw[,3], sw_2023 = sw[,4], sw_2024 = sw[,5], sw_2025 = sw[,6],
        sw_ratio_2025_2022 = sw[,6]/sw[,3], wha_odds_2022_2021 = w[,3]/w[,2],
        wha_odds_2025_2014 = w[,6]/w[,1], small_odds_2022_2021 = j[,3]/j[,2],
        cpue_ratio_2022_2014 = p$vulnerable[,3]/p$vulnerable[,1],
        cpue_ratio_2024_2022 = p$vulnerable[,5]/p$vulnerable[,3])
}

v1_observed_contrasts <- function(ctx) {
  s <- v1_read_surveys()
  z <- read.csv("data/historical-seasonal-cpue.csv")
  seasons <- function(n) {
    x <- z[z$season == n, ]
    stopifnot(identical(x$year, s$year), all(x$status == "diagnostic_only_same_catches"))
    x$mean_net_hour
  }
  p <- list(spring_winter = seasons("Spring") / seasons("Winter"), wha = s$wha/s$focal,
            juvenile = s$juvenile/s$measured, vulnerable = s$count/ctx$exposure)
  as.data.frame(v1_contrasts(lapply(p, function(x) matrix(x, nrow = 1L))))
}

# Range of expectations across declared models. These are neither predictive
# intervals nor tests. Finite samples can exceed the range of expectations.
v1_ranges <- function(lib, calendar) {
  x <- v1_contrasts(lib$pred)
  stopifnot(all(is.finite(x)))
  data.frame(hyp = lib$hyp, calendar, n = nrow(lib$z), contrast = colnames(x),
             lower = apply(x, 2, min), upper = apply(x, 2, max), row.names = NULL)
}

# Exact lower/upper CDF for complete and unlocated histogram counts, allowing
# any position within a 10 mm bin. The sex totals condition the comparison.
v1_length_bounds <- function(cuts = seq(400, 850, by = 50)) {
  d <- read.csv("data/historical-length-bins.csv")
  v1_group(d, c("year","sex"), function(x) {
    centre <- x$bin_centre_mm
    count <- x$count
    below <- function(k) sum(count[!is.na(centre) & centre+5 <= k])
    possible <- function(k) sum(count[is.na(centre) | centre-5 < k])
    data.frame(cut_mm = cuts, n = sum(count), unlocated = sum(count[is.na(centre)]),
               min_below = vapply(cuts, below, numeric(1)),
               max_below = vapply(cuts, possible, numeric(1)))
  })
}

v1_length_cdf <- function(ctx, pred, cuts = seq(400, 850, by = 50)) {
  stopifnot(identical(pred$length_years, .V1_YEARS))
  do.call(rbind, lapply(c("F","M"), function(sex) {
    keep <- ctx$sex == sex
    x <- pred$length_probs[, keep, drop = FALSE]
    cdf <- (x/rowSums(x)) %*% (outer(ctx$tl[keep], cuts, "<")*1)
    data.frame(year = rep(.V1_YEARS, length(cuts)), sex,
               cut_mm = rep(cuts, each = length(.V1_YEARS)), expected = as.vector(cdf))
  }))
}

# Exact state-level targets for the locked 11 censuses and 10 transitions.
# Independent scale draws are applied only to the three abundance columns.
v1_demographic_targets <- function(summary, mapping) {
  a <- summary$annual
  stopifnot(identical(rownames(a), as.character(2014:2024)),
            is.na(a[11, "survivors"]), all(a[1:10, "survivors"] <= a[1:10, "mature"]),
            all(a[, "mature"] > 0), mapping %in% c("gear","all"))
  y <- unname(a[, "mature"])
  den <- summary$n14[[mapping]]
  # With equally spaced years, beta = sum((time-mean(time))*log N)/sum((time-mean(time))^2).
  c(adult_arithmetic = mean(y)/den, adult_geometric = exp(mean(log(y)))/den,
    female_arithmetic = mean(a[, "female"])/den,
    lambda_endpoint = (y[11]/y[1])^.1, lambda_ols = exp(sum((-5:5)*log(y))/110),
    survival = sum(a[1:10,"survivors"])/sum(y[1:10]))
}

v1_anchor_diagnostic <- function(ctx) {
  anchor <- ctx$bundle$params$n0_2014_free_swimming
  rate <- ctx$bundle$params$v1_cpue_anchor
  do.call(rbind, lapply(0:1, function(flag) {
    z <- v1_point(ctx)
    z$replacement <- flag
    pred <- v1_predict(ctx, z)
    do.call(rbind, lapply(c("all","gear"), function(m) {
      a <- v1_scale(pred, anchor, rate, m)
      data.frame(replacement = flag, mapping = m, n2014_all = a$n2014_all, q0 = a$q0,
                 rate_ratio_2025_2014 = a$expected_rate[6]/a$expected_rate[1])
    }))
  }))
}
