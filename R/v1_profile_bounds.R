# Exact screening for many refits of the same full six-survey design.
# A tangent to a concave log-likelihood is a global upper bound. Use it
# only to rule out candidates that cannot possibly beat a directly evaluated
# competitor. All results are re-evaluated using the ordinary profile code.
v1_prepare_profile <- function(lib) {
  if (isTRUE(lib$cfg$score_site) || !is.finite(lib$cfg$phi_j)) return(lib)
  # Bin similar count offsets on log scale. All rows in a bin use a single
  # supporting plane at the within-bin mean, with intercept profiled there.
  x <- log(lib$mu)
  key <- do.call(paste, as.data.frame(round(x*6)))
  group <- match(key, unique(key))
  g <- rowsum(x,group,reorder = FALSE)/tabulate(group)
  dx <- x - g[group, , drop = FALSE]
  # For marks use separate supporting lines on the probability scale.
  p <- lib$pred$juvenile
  width <- 512L
  idx <- floor(p*width)+1L
  centre <- (seq_len(width)-.5)/width
  lib$planes <- list(group = group, mu = exp(g), dx = dx, idx = idx,
                     centre = centre, dp = p-centre[idx])
  lib
}

v1_profile_bound <- function(lib, d) {
  t <- lib$planes
  s <- d$survey
  y <- s$count
  k <- lib$cfg$size
  # The NB log PMF is concave in log mean = log rate + log offset.
  # After profiling, the gradient in log rate vanishes at interior optima.
  # At a bound its contribution in any feasible direction is nonpositive.
  # Include the maximum possible residual term to cover solve tolerance.
  g <- v1_nb_profile(t$mu, y, k, lib$rate_bounds)
  score <- numeric(length(g$rate))
  u <- g$loglik[t$group]
  for (i in seq_along(y)) {
    m <- t$mu[, i] * g$rate
    grad <- k*(y[i]-m)/(k+m)
    score <- score + grad
    u <- u + grad[t$group]*t$dx[, i]
  }
  extra <- pmax(score*log(lib$rate_bounds[1]/g$rate),score*log(lib$rate_bounds[2]/g$rate))
  u <- u + extra[t$group]
  # Up to additive constants the beta-binomial log PMF is the sum of
  # log(phi*p+j) for j < y and log(phi*(1-p)+j) for j < n-y.
  phi <- lib$cfg$phi_j
  a <- phi*t$centre
  b <- phi*(1-t$centre)
  base <- lbeta(a,b)
  derivative <- digamma(b)-digamma(a)
  for (i in seq_along(y)) {
    w <- s$juvenile[i]
    n <- s$measured[i]
    v <- lchoose(n,w) + lbeta(a+w,b+n-w) - base
    slope <- phi*(digamma(a+w)-digamma(b+n-w)+derivative)
    ix <- t$idx[,i]
    u <- u + v[ix] + slope[ix]*t$dp[,i]
  }
  if (!is.null(d$tel)) {
    lt <- lib$log_s %*% d$tel$alive_days + lib$log_fail %*% d$tel$failures
    u <- u + as.numeric(lt)[lib$state]
  }
  u
}

v1_profile_subset <- function(lib, d, ix) {
  part <- lib
  part$z <- lib$z[ix, , drop = FALSE]
  part$state <- lib$state[ix]
  for (nm in c("mu","log_j","log_ad")) part[[nm]] <- lib[[nm]][ix, , drop = FALSE]
  for (nm in c("juvenile","wha")) part$pred[[nm]] <- lib$pred[[nm]][ix, , drop = FALSE]
  x <- v1_profile_exact(part, d)
  x$i <- unname(ix[x$i])
  x
}

v1_profile <- function(lib, d) {
  if (is.null(lib$planes) || !identical(d$survey$year, .V1_YEARS)) return(v1_profile_exact(lib,d))
  u <- v1_profile_bound(lib, d)
  if (!all(is.finite(u))) stop("Non-finite profile bound")
  first <- which.max(u)
  fit <- v1_profile_subset(lib, d, first)
  keep <- which(u >= fit$loglik - 1e-7)
  if (!first %in% keep) stop("Profile bound violated")
  if (length(keep) > 1L) fit <- v1_profile_subset(lib, d, keep)
  if (fit$loglik > u[fit$i] + 1e-7) stop("Profile bound violated")
  fit
}
