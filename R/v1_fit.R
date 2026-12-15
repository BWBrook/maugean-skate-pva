# Inference on an explicit finite set of population and observation models.
# Only the annual catch-rate intercept is continuous. Its log-uniform
# prior is integrated by midpoint quadrature. The Chao scale is ancillary
# to all comparisons and is propagated independently after fitting.

v1_fold <- function(d, part = c("train", "test", "full")) {
  part <- match.arg(part)
  ix <- switch(part, train = .V1_TRAIN, test = .V1_TEST, full = seq_along(.V1_YEARS))
  s <- d$survey[match(.V1_YEARS[ix], d$survey$year), , drop = FALSE]
  rownames(s) <- NULL
  v1_validate_survey(s)
  if (part == "test") return(list(survey = s, tel = NULL, chao = NULL))
  stopifnot(length(d$tel$alive_days) == 12L, length(d$tel$failures) == 12L,
            all(is.finite(unlist(d$tel))), all(unlist(d$tel) >= 0),
            length(d$chao) == 1L, is.finite(d$chao), d$chao > 0)
  list(survey = s, tel = d$tel, chao = d$chao)
}

# Each summary is scored once. Additional deployments, measurement and
# focal-site denominators condition the two mark distributions. Their
# ancillary design probabilities cancel in all candidate comparisons.
v1_mark_ll <- function(p, y, n, phi) {
  ll <- numeric(nrow(p))
  for (i in seq_along(y)) {
    u <- p[, i]
    if (is.finite(phi)) {
      a <- u*phi
      b <- (1-u)*phi
      ll <- ll + lchoose(n[i],y[i]) + lbeta(a+y[i], b+n[i]-y[i]) - lbeta(a,b)
    } else ll <- ll + dbinom(y[i],n[i],u,log = TRUE)
  }
  ll
}

v1_blocks <- function(lib, d) {
  s <- d$survey
  ix <- match(s$year, .V1_YEARS)
  j <- s$juvenile
  n <- s$measured
  lj <- as.numeric(lib$log_j[, ix, drop = FALSE] %*% j +
                   lib$log_ad[, ix, drop = FALSE] %*% (n-j)) + sum(lchoose(n, j))
  if (is.finite(lib$cfg$phi_j)) {
    lj <- v1_mark_ll(lib$pred$juvenile[, ix, drop = FALSE], j, n, lib$cfg$phi_j)
  }
  lw <- numeric(nrow(lib$z))
  if (lib$cfg$score_site) for (k in seq_along(ix)) {
    i <- ix[k]
    y <- s$wha[k]
    m <- s$focal[k]
    if (is.finite(lib$cfg$phi)) {
      a <- lib$alpha[, i]
      b <- lib$beta[, i]
      lw <- lw + lchoose(m, y) + lbeta(a+y, b+m-y) - lib$lbeta0[, i]
    } else lw <- lw + dbinom(y, m, lib$pred$wha[, i], log = TRUE)
  }
  lt <- numeric(nrow(lib$z))
  if (!is.null(d$tel)) {
    lt <- as.numeric(lib$log_s %*% d$tel$alive_days + lib$log_fail %*% d$tel$failures)[lib$state]
  }
  list(juvenile = lj, site = lw, telemetry = lt, joint = lj + lw + lt)
}

# Cache the two data-independent parts of the NB log PMF at each node.
# No empirical catches, observed denominators or fitted offsets enter here.
v1_cache <- function(lib, nq = 49L) {
  stopifnot(nq >= 2L, nq == as.integer(nq))
  b <- log(lib$rate_bounds)
  rate <- exp(b[1] + (seq_len(nq) - .5) * diff(b) / nq)
  k <- lib$cfg$size
  cc <- lapply(seq_along(.V1_YEARS), function(j) {
    mu <- outer(lib$mu[, j], rate)
    lden <- log(k + mu)
    list(base = k * (log(k) - lden), slope = log(mu) - lden)
  })
  lib$quadrature <- list(rate = rate, cc = cc)
  lib
}

v1_posterior <- function(lib, d, retain = TRUE) {
  grid <- lib$quadrature
  if (is.null(grid)) stop("Call v1_cache() before integration")
  s <- d$survey
  ix <- match(s$year, .V1_YEARS)
  y <- s$count
  k <- lib$cfg$size
  x <- v1_blocks(lib, d)$joint + sum(lgamma(y+k) - lgamma(k) - lgamma(y+1))
  for (t in seq_along(ix)) {
    cc <- grid$cc[[ix[t]]]
    x <- x + cc$base + y[t] * cc$slope
  }
  top <- max(x)
  u <- exp(x - top)
  norm <- sum(u)
  if (!is.finite(norm) || norm <= 0) stop("Invalid posterior normalisation")
  list(hyp = lib$hyp, years = s$year, log_ev = top + log(norm) - log(length(x)),
       weights = rowSums(u)/norm, rate_weights = colSums(u)/norm,
       joint = if (retain) u/norm else NULL)
}

v1_softmax <- function(x) {
  u <- exp(x - max(x))
  u / sum(u)
}

v1_train <- function(libs, d) {
  train <- v1_fold(d, "train")
  fits <- lapply(libs, v1_posterior, d = train)
  lev <- vapply(fits, function(f) f$log_ev, numeric(1))
  list(fits = fits, log_ev = lev, model_prob = v1_softmax(lev), winner = names(which.max(lev)))
}

# Deterministic inverse-CDF stratification. The arithmetically spaced
# quantiles reduce integration noise without sharing outcome RNG streams.
v1_nodes <- function(fit, lib, n = 4096L, u = (seq_len(n)-.5)/n) {
  stopifnot(!is.null(fit$joint), fit$hyp == lib$hyp, all(u > 0 & u < 1),
            nrow(fit$joint) == nrow(lib$z))
  cum <- cumsum(fit$joint)
  i <- findInterval(u, cum/cum[length(cum)])
  list(i = 1L + i %% nrow(lib$z), rate = lib$quadrature$rate[1L + i %/% nrow(lib$z)])
}

v1_quantile <- function(x, w, probs = c(.05, .25, .5, .75, .95)) {
  stopifnot(length(w) == length(x), all(w >= 0), sum(w) > 0)
  idx <- order(x)
  cum <- cumsum(w[idx])/sum(w)
  vapply(probs, function(p) x[idx[which(cum >= p)[1L]]], numeric(1))
}

# Predict a vector of future counts and the two marks *conditional* on
# the assessor's sample sizes, passed in only after training is sealed.
v1_predictive <- function(lib, fit, test, seed, n = 4096L, raw = FALSE) {
  stopifnot(identical(fit$years, .V1_YEARS[.V1_TRAIN]),
            identical(test$survey$year, .V1_YEARS[.V1_TEST]),
            is.null(test$tel), is.null(test$chao))
  set.seed(seed)
  nodes <- v1_nodes(fit, lib, n)
  ii <- nodes$i
  phi <- lib$cfg$phi
  years <- lapply(seq_along(.V1_TEST), function(k) {
    j <- .V1_TEST[k]
    s <- test$survey[k, ]
    pw <- lib$pred$wha[ii, j]
    if (is.finite(phi)) pw <- rbeta(n, pw*phi, (1-pw)*phi)
    pj <- lib$pred$juvenile[ii, j]
    prec <- lib$cfg$phi_j
    if (is.finite(prec)) pj <- rbeta(n, pj*prec, (1-pj)*prec)
    cbind(count = rnbinom(n, mu = lib$mu[ii, j] * nodes$rate, size = lib$cfg$size),
          juvenile = rbinom(n, s$measured, pj),
          wha = rbinom(n, s$focal, pw))
  })
  if (raw) return(years)
  v1_intervals(years, test)
}

v1_intervals <- function(years, test) {
  do.call(rbind, lapply(seq_along(years), function(k) {
    yy <- years[[k]]
    s <- test$survey[k, ]
    qq <- apply(yy, 2, quantile, probs = c(.025,.5,.975), type = 1, names = FALSE)
    obs <- as.numeric(unlist(s[colnames(yy)]))
    data.frame(year = s$year, measure = colnames(yy), observed = obs,
               lower = qq[1, ], median = qq[2, ], upper = qq[3, ],
               covered = (obs >= qq[1, ] & obs <= qq[3, ]), row.names = NULL)
  }))
}

# Draw one hypothesis per trajectory, then one parameter node for all
# future years. Mixture weights are based exclusively on training data.
v1_mixture <- function(libs, tr, test, seed, n = 4096L) {
  u <- (seq_len(n)-.5)/n
  m <- tabulate(1L + findInterval(u, cumsum(tr$model_prob)), nbins = length(libs))
  stopifnot(sum(m) == n)
  samples <- lapply(which(m > 0L), function(i) {
    v1_predictive(libs[[i]], tr$fits[[i]], test, seed + i, n = m[i], raw = TRUE)
  })
  years <- lapply(seq_along(.V1_TEST), function(k) do.call(rbind, lapply(samples, "[[", k)))
  v1_intervals(years, test)
}

# Continuous bounded NB profile for refitting the composite null. The
# log-rate score is strictly decreasing for all positive means. Newton
# roots are checked, with bisection for bad or boundary-near starts.
v1_nb_profile <- function(mu, y, size, bounds) {
  k <- size
  lo <- bounds[1]
  hi <- bounds[2]
  rate <- pmin(pmax(sum(y)/rowSums(mu), lo), hi)
  grad <- function(r) {
    m <- mu*r
    g <- numeric(length(r))
    h <- g
    for (j in seq_along(y)) {
      a <- m[, j]
      g <- g + (y[j]-a)/(k+a)
      h <- h + (k+y[j])*a/(k+a)^2
    }
    list(g = g, h = h)
  }
  for (i in 1:10) {
    gh <- grad(rate)
    next_rate <- pmin(pmax(rate * exp(pmax(-2, pmin(2, gh$g/gh$h))), lo), hi)
    change <- max(abs(next_rate/rate - 1))
    rate <- next_rate
    if (change < 1e-10) break
  }
  g <- grad(rate)$g
  bad <- (g < -1e-8 & rate > lo) | (g > 1e-8 & rate < hi)
  if (any(bad)) {
    for (i in which(bad)) {
      score <- function(a) sum((y-mu[i, ]*a)/(k+mu[i, ]*a))
      rate[i] <- if (score(lo) <= 0) lo else if (score(hi) >= 0) hi else
        uniroot(score, bounds, tol = 1e-13)$root
    }
  }
  ll <- numeric(length(rate))
  for (j in seq_along(y)) ll <- ll + dnbinom(y[j], size = k, mu = rate*mu[, j], log = TRUE)
  list(rate = rate, loglik = ll)
}

v1_profile_exact <- function(lib, d) {
  s <- d$survey
  ix <- match(s$year, .V1_YEARS)
  k <- lib$cfg$size
  b <- v1_blocks(lib, d)
  cnt <- v1_nb_profile(lib$mu[, ix, drop = FALSE], s$count, k, lib$rate_bounds)
  ll <- b$joint + cnt$loglik
  i <- which.max(ll)
  # Total discrepancy is calibrated by simulation, with the very same
  # nuisance search in each replicate. No chi-squared approximation.
  dc <- 2*(sum(dnbinom(s$count, size = k, mu = s$count, log = TRUE)) - cnt$loglik[i])
  dj <- 2*(sum(dbinom(s$juvenile, s$measured, s$juvenile/pmax(1, s$measured), log = TRUE)) -
           b$juvenile[i])
  if (is.finite(lib$cfg$phi_j)) {
    pj <- lib$pred$juvenile[i, ix]
    v <- s$measured * pj * (1-pj) * (s$measured + lib$cfg$phi_j)/(1 + lib$cfg$phi_j)
    dj <- sum((s$juvenile-s$measured*pj)^2 / pmax(1e-12, v))
  }
  pw <- lib$pred$wha[i, ix]
  phi <- lib$cfg$phi
  scale <- if (is.finite(phi)) (s$focal+phi)/(1+phi) else 1
  dw <- sum((s$wha-s$focal*pw)^2 / pmax(1e-12, s$focal*pw*(1-pw)*scale))
  if (!lib$cfg$score_site) dw <- 0
  dt <- 0
  if (!is.null(d$tel)) {
    # Four calendar blocks (Nov-Dec, Jan-Apr, May-Jul, Aug-Oct), with
    # observed time at risk. Constant partition across window alternatives.
    risk <- d$tel$alive_days + d$tel$failures
    mu <- risk * -expm1(lib$log_s[lib$state[i], ])
    grp <- rep(1:4, c(2,4,3,3))
    E <- as.vector(rowsum(mu, grp))
    O <- as.vector(rowsum(d$tel$failures, grp))
    dt <- sum((O-E)^2/pmax(1e-12, E))
  }
  distance <- c(count = dc, juvenile = dj, site = dw, telemetry = dt)
  list(hyp = lib$hyp, i = i, rate = cnt$rate[i], loglik = ll[i],
       components = distance, stat = sum(distance))
}

v1_bootstrap <- function(ctx, lib, d, B, seed, fitted = v1_profile(lib, d)) {
  stopifnot(B >= 1, fitted$hyp == lib$hyp, identical(d$survey$year, .V1_YEARS))
  set.seed(seed)
  pred <- v1_row(lib, fitted$i)
  sims <- replicate(B, {
    ds <- v1_draw(ctx, pred, fitted$rate, lib$cfg)
    if (is.null(d$tel)) ds$tel <- NULL
    v1_profile(lib, ds)$components
  })
  tail_prob <- function(z, val) (1 + sum(z >= val))/(B+1)
  p <- tail_prob(colSums(sims), fitted$stat)
  list(fitted = fitted, p = p, B = B, mcse = sqrt(p*(1-p)/(B+1)),
       p_components = vapply(seq_along(fitted$components), function(i)
         tail_prob(sims[i, ], fitted$components[i]), numeric(1)),
       draws = sims)
}
