# Pooled benign dynamics. Competition is harbour-wide and movement conserves
# individuals, so the two sex-by-age vectors and one egg queue suffice.
# Survival does not depend on maturity. The fraction mature at each age is
# invariant under the proportional shocks in this experiment.

baseline_life <- function(bundle, cap, maturity, mortality, productivity) {
  p <- bundle$params
  tau <- as.integer(p$egg_incubation_months)
  schedule <- function(H) build_life_schedule(bundle$rates_table, p, max_age = cap,
    maturity_col = maturity, longevity_mode = mortality, H = H, match_productivity = FALSE)
  s <- schedule(p$egg_hatch_surv_benign)
  f <- s$female
  r <- sum(c(1, cumprod(head(f$p_surv, -1))) * f$daughters_per_female)
  H <- s$params$H / switch(productivity, operational = 1, middle = sqrt(r),
                          replacement = r, stop("Unknown productivity"))
  s <- schedule(H)
  m <- build_monthly_life_table(s, tau)
  fs <- subset(m$rates, is_egg == 0)
  n <- nrow(fs) %/% 2L
  f <- seq_len(n)
  age <- rep(f - 1L, 2L)
  mature <- s$female$p_mature[age[f] %/% 12L + 1L]
  mothers <- which(age[f] > 0 & age[f] %% 12L == 0 & mature > 0)
  r0 <- if (productivity == "replacement") 1 else m$R0
  stopifnot(n == cap * 12L + 1L, tau == 7L, all(age[mothers] > 24L), r0 >= 1,
            identical(fs$sex, rep(c("F", "M"), each = n)),
            all(fs$p_surv_month[c(n, 2*n)] == 0), abs(r0 - m$R0) < 1e-10)
  list(s = s, tau = tau, n = n, f = f, r0 = r0, H = H,
       annual = m$lambda_annualized, sex = c(s$params$female_prob, 1-s$params$female_prob),
       mature = mature, mothers = mothers, eggs_per = mature[mothers] * s$params$b * s$params$E,
       free = seq_len(2*n), eggs = 2*n + seq_len(tau), birth = c(1L, n+1L),
       surv = fs$p_surv_month, early = which(age < 24L), hatch = H^(1/tau),
       source = which(age < n-1L), productivity = productivity)
}

baseline_feedback <- function(curve, locus, K, r0) {
  stopifnot(length(K) == 1L, is.finite(K), K > 0, is.finite(r0), r0 >= 1,
            locus %in% c("fertility", "nursery", "none"),
            (curve == "none") == (locus == "none"))
  fun <- switch(curve, BH = OpenPVA::beverton_holt_multiplier,
                Ricker = OpenPVA::ricker_multiplier,
                none = function(n, capacity, growth) rep(1, length(n)),
                stop("Unknown feedback curve"))
  # -d log D / d log N at K.
  elasticity <- switch(curve, BH = (r0-1)/r0, Ricker = log(r0), none = 0)
  list(curve = curve, locus = locus, K = K, r0 = r0, elasticity = elasticity,
       multiplier = fun)
}

baseline_equilibrium <- function(life, dd) {
  l <- life
  d <- dd$multiplier(dd$K, dd$K, dd$r0)
  stopifnot(abs(d*l$r0 - 1) < 1e-10)
  s <- l$surv
  if (dd$locus == "nursery") s[l$early] <- s[l$early] * d^(1/24)
  # Unit input of hatchlings of both sexes. Seven cohorts are back-calculated
  # from hatch flux, allowing egg density to differ between placements.
  free <- unlist(lapply(1:2, function(j)
    l$sex[j] * c(1, cumprod(s[(j-1L)*l$n + seq_len(l$n-1L)]))))
  x <- c(free, l$hatch^(0:(l$tau-1L)) / l$H)
  x * (dd$K / sum(free))
}

baseline_step <- function(l, dd, x) {
  d <- dd$multiplier(sum(x[l$free]), dd$K, dd$r0)
  survivors <- x[l$free] * l$surv
  if (dd$locus == "nursery") survivors[l$early] <- survivors[l$early] * d^(1/24)
  incubating <- x[l$eggs] * l$hatch
  y <- numeric(length(x))
  y[l$source+1L] <- survivors[l$source]
  y[l$birth] <- incubating[l$tau] * l$sex
  y[l$eggs[-1L]] <- incubating[-l$tau]
  laid <- sum(y[l$mothers] * l$eggs_per)
  y[l$eggs[1]] <- if (dd$locus == "fertility") laid * d else laid
  stopifnot(all(y >= 0), all(is.finite(y)),
            abs(sum(y[l$free]) - sum(survivors) - incubating[l$tau]) < 1e-9 * max(1, sum(y)),
            abs(sum(y[l$eggs]) - y[l$eggs[1]] - sum(incubating[-l$tau])) < 1e-9 * max(1, sum(y)))
  y
}

baseline_jacobian <- function(l, dd, x) {
  # At K the derivative is the fixed-density projection plus a rank-one
  # term for the derivative of D. The terminal age dies before the next census.
  a <- matrix(0, length(x), length(x))
  a[cbind(l$source+1L, l$source)] <- l$surv[l$source]
  if (dd$locus == "nursery") a[l$early+1L, ] <- a[l$early+1L, ] / dd$r0^(1/24)
  a[cbind(l$birth, l$eggs[l$tau])] <- l$hatch * l$sex
  a[cbind(l$eggs[-1], l$eggs[-l$tau])] <- l$hatch
  a[l$eggs[1], ] <- as.numeric(crossprod(l$eggs_per, a[l$mothers, , drop = FALSE]))
  if (dd$locus == "fertility") a[l$eggs[1], ] <- a[l$eggs[1], ] / dd$r0
  stopifnot(max(abs(a %*% x - x)) < 1e-9)
  rows <- if (dd$locus == "nursery") l$early + 1L else l$eggs[1]
  slope <- dd$elasticity / if (dd$locus == "nursery") 24 else 1
  a[rows, l$free] <- a[rows, l$free] - slope * x[rows] / dd$K
  for (v in list(x, x * sin(seq_along(x)), x * (seq_along(x) %in% l$eggs))) {
    eps <- 1e-5
    fd <- (baseline_step(l, dd, x+eps*v) - baseline_step(l, dd, x-eps*v)) / (2*eps)
    stopifnot(max(abs(a %*% v - fd)) < 1e-6)
  }
  a
}

baseline_counts <- function(l, x) {
  c(free = sum(x[l$free]), mature_f = sum(x[l$f]*l$mature),
    eggs = sum(x[l$eggs]), hatches = sum(x[l$birth]))
}

baseline_recovery <- function(l, dd, equilibrium, shock, horizon) {
  x <- equilibrium
  sub <- if (shock == "fish") l$free else seq_along(x)
  x[sub] <- x[sub] / 2
  records <- matrix(NA_real_, 12*horizon+1L, 4L)
  base <- baseline_counts(l, equilibrium)
  colnames(records) <- names(base)
  records[1, ] <- baseline_counts(l, x) / base
  for (t in seq_len(12*horizon)) {
    x <- baseline_step(l, dd, x)
    records[1+t, ] <- baseline_counts(l, x) / base
  }
  stopifnot(max(abs(records[1L+seq_len(l$tau), "hatches"] -
                   if (shock == "fish") 1 else .5)) < 1e-10)
  z <- records[1L+12L*(0:horizon), , drop = FALSE]
  sustained <- function(v) {
    last <- max(c(-1L, which(v < .9) - 1L))
    if (last == horizon) NA_integer_ else last + 1L
  }
  list(trace = data.frame(year = 0:horizon, z[, 1:3]),
       summary = data.frame(free_90 = sustained(z[, 1]), mature_f_90 = sustained(z[, 2]),
                            min_free = min(records[, 1]), min_mature_f = min(records[, 2]),
                            free_27 = z[horizon+1L, 1], mature_f_27 = z[horizon+1L, 2],
                            eggs_27 = z[horizon+1L, 3]))
}
