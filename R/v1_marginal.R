# Conditional historical prediction. The global nuisance levels are mixed
# across a complete study, never independently redrawn for each year.
v1_settings <- function(ctx, nq = 97L) {
  p <- ctx$bundle$params
  bounds <- log(v1_limits(ctx, "v1_cpue_anchor"))
  levels <- function(key) sort(c(v1_limits(ctx,key),p[[key]]))
  list(delta = seq(0,p$v1_soak_exponent,length.out = 3L),
       k = levels("v1_count_size"), phi_j = c(v1_limits(ctx,"v1_length_precision")[1],
                                                p$v1_length_precision, Inf),
       phi_w = levels("v1_site_precision"), rw = levels("v1_log_rate_rw_sd"),
       rate = exp(bounds[1] + (seq_len(nq)-.5)*diff(bounds)/nq),
       calendar = c("central","early","late"), windows = c(4L,7L,12L))
}

v1_logsum <- function(x) {
  m <- max(x)
  if (is.infinite(m) && m < 0) return(m)
  m + log(sum(exp(x-m)))
}

v1_row_logmean <- function(x) {
  stopifnot(is.matrix(x), ncol(x) > 0L)
  if (ncol(x) == 1L) return(as.numeric(x))
  m <- x[cbind(seq_len(nrow(x)),max.col(x,ties.method = "first"))]
  m + log(rowMeans(exp(x-m)))
}

# Direct NB log mass. Vectorise over reference rates, preserving even a
# one-row design. The fixed offset is mean CPUE in 2014 times exposure.
v1_nb_log_grid <- function(s, mu, rate, k) {
  stopifnot(ncol(mu) == nrow(s))
  x <- matrix(0, nrow(mu), length(rate))
  y <- s$count
  for (i in seq_along(y)) {
    v <- outer(mu[,i], rate)
    x <- x + y[i]*log(v) - (y[i]+k)*log(k+v)
  }
  x + sum(lgamma(y+k) - lgamma(k) - lgamma(y+1) + k*log(k))
}

v1_count_mass <- function(ctx, lib, s, settings) {
  ix <- match(s$year, .V1_YEARS)
  nodes <- expand.grid(delta = settings$delta, k = settings$k)
  # Explicit reference rate, parameterised independently of the Chao
  # mapping. The offset is anchored to be the same in 2014 for every delta.
  rel <- lib$pred$vulnerable[,ix,drop = FALSE]/lib$pred$vulnerable[,1L]
  ans <- matrix(NA_real_, nrow(rel), nrow(nodes))
  blocks <- split(seq_len(nrow(rel)),(seq_len(nrow(rel))-1L) %/% 4096L)
  for (i in seq_len(nrow(nodes))) {
    exposure <- v1_exposure(ctx,nodes$delta[i])[ix]
    mu <- sweep(rel, 2L, exposure, "*")
    for (j in blocks) {
      ll <- v1_nb_log_grid(s, mu[j, ,drop = FALSE], settings$rate, nodes$k[i])
      ans[j,i] <- v1_row_logmean(ll)
    }
  }
  list(nodes = nodes, logmass = ans, total = v1_row_logmean(ans))
}

v1_size_mass <- function(lib,s,settings) {
  ix <- match(s$year, .V1_YEARS)
  p <- lib$pred$juvenile[,ix,drop = FALSE]
  ans <- do.call(cbind, lapply(settings$phi_j, function(phi)
    v1_mark_ll(p, s$juvenile, s$measured, phi)))
  list(phi = settings$phi_j, logmass = ans, total = v1_row_logmean(ans))
}

v1_tag_mass <- function(lib, tel) {
  if (is.null(tel)) return(numeric(nrow(lib$z)))
  as.numeric(lib$log_s %*% tel$alive_days + lib$log_fail %*% tel$failures)[lib$state]
}

# Training and full fits must be requested separately. Since the two
# margins of the pooled catch cannot be paired and the spatial sampling
# fractions are unknown, no site outcome enters the primary weights.
v1_marginal <- function(ctx, lib, d, settings = v1_settings(ctx)) {
  stopifnot(!lib$cfg$score_site, lib$cfg$independent_tags)
  v1_validate_survey(d$survey)
  ct <- v1_count_mass(ctx, lib, d$survey, settings)
  size <- v1_size_mass(lib, d$survey, settings)
  tag <- v1_tag_mass(lib, d$tel)
  loglik <- ct$total + size$total + tag
  list(hyp = lib$hyp, years = d$survey$year, counts = ct, size = size, tag = tag,
       loglik = loglik, weights = v1_softmax(loglik), log_ev = v1_logsum(loglik)-log(length(loglik)),
       no_tag_ev = v1_logsum(ct$total+size$total)-log(length(loglik)),
       counts_ev = v1_logsum(ct$total)-log(length(loglik)))
}

# Integrate conditional probabilities for each nuisance level. These
# summaries show whether the three training years appreciably update
# the spring coefficient, calendar allocation or dispersion levels.
v1_marginals <- function(lib, fit) {
  w <- fit$weights
  table1 <- function(key, value, weight) {
    parts <- split(seq_along(value), value)
    do.call(rbind, lapply(parts, function(ix) {
      data.frame(parameter = key, level = value[ix[1L]], prior = length(ix)/length(value),
                 posterior = sum(weight[ix]))
    }))
  }
  conditional <- function(x) colSums(exp(x$logmass-x$total)*w)/ncol(x$logmass)
  nw <- conditional(fit$counts)
  out <- rbind(table1("delta", fit$counts$nodes$delta,nw),
               table1("k", fit$counts$nodes$k,nw),
               table1("phi_j", fit$size$phi,conditional(fit$size)))
  for (nm in setdiff(names(lib$z),"hyp")) {
    if (length(unique(lib$z[[nm]])) > 1L) out <- rbind(out, table1(nm, lib$z[[nm]], w))
  }
  rownames(out) <- NULL
  stopifnot(max(abs(tapply(out$posterior,out$parameter,sum)-1)) < 1e-8)
  out
}

# Legal posterior draws preserve one component, one biological setting
# and one nuisance setting for all three future survey years.
v1_pick_cond <- function(x) {
  u <- runif(nrow(x))
  p <- exp(x-v1_row_logmean(x))/ncol(x)
  i <- rep.int(1L,nrow(x))
  if (ncol(x) > 1L) for (j in seq_len(ncol(x)-1L)) {
    u <- u-p[,j]
    i <- i + (u > 0)
  }
  i
}

v1_pick <- function(p, n) {
  stopifnot(all(is.finite(p)), all(p >= 0), sum(p) > 0)
  cs <- cumsum(p)
  findInterval(runif(n),cs/cs[length(cs)]) + 1L
}

v1_future_nodes <- function(ctx, lib, fit, d, settings, n, seed) {
  stopifnot(identical(d$survey$year, .V1_YEARS[.V1_TRAIN]),
            identical(fit$years, d$survey$year), fit$hyp == lib$hyp, n >= 1L)
  set.seed(seed)
  i <- v1_pick(fit$weights,n)
  k <- v1_pick_cond(fit$counts$logmass[i,,drop = FALSE])
  nodes <- fit$counts$nodes[k, ]
  phi <- fit$size$phi[v1_pick_cond(fit$size$logmass[i,,drop = FALSE])]
  a <- numeric(n)
  rel <- lib$pred$vulnerable[i,,drop = FALSE]/lib$pred$vulnerable[i,1L]
  mu <- rel
  for (ix in split(seq_len(n),k)) {
    off <- v1_exposure(ctx,nodes$delta[ix[1L]])
    mu[ix, ] <- sweep(rel[ix,,drop = FALSE],2L,off,"*")
    ll <- v1_nb_log_grid(d$survey, mu[ix,.V1_TRAIN,drop = FALSE], settings$rate,nodes$k[ix[1L]])
    a[ix] <- settings$rate[v1_pick_cond(ll)]
  }
  stopifnot(all(a > 0))
  list(i = i, k = nodes$k, delta = nodes$delta, phi_j = phi, rate = a,
       phi_w = settings$phi_w[sample.int(length(settings$phi_w), n, replace = TRUE)],
       mu = (mu*a)[,.V1_TEST,drop = FALSE],
       juvenile = lib$pred$juvenile[i,.V1_TEST,drop = FALSE],
       wha = lib$pred$wha[i,.V1_TEST,drop = FALSE],
       spring_winter = lib$pred$spring_winter[i,.V1_TEST,drop = FALSE])
}

# Holdout check. The size and site sample sizes enter after the draws
# are fixed. No measured count or composition is needed for a forecast.
v1_future_sim <- function(nodes, seed, denominators = NULL) {
  set.seed(seed)
  n <- length(nodes$k)
  mark <- function(p, phi) {
    ix <- is.finite(phi)
    p[ix] <- rbeta(sum(ix),p[ix]*phi[ix],(1-p[ix])*phi[ix])
    p
  }
  years <- .V1_YEARS[.V1_TEST]
  if (!is.null(denominators)) {
    stopifnot(identical(denominators$year, years),
              setequal(names(denominators),c("year","measured","focal")))
  }
  latent <- lapply(seq_along(years), function(j) {
    cbind(count = rnbinom(n,size = nodes$k,mu = nodes$mu[,j]),
          juvenile = mark(nodes$juvenile[,j],nodes$phi_j),
          wha = mark(nodes$wha[,j],nodes$phi_w),
          spring_winter = nodes$spring_winter[,j])
  })
  if (is.null(denominators)) return(latent)
  lapply(seq_along(years), function(j) {
    yy <- latent[[j]]
    yy[,"juvenile"] <- rbinom(n,denominators$measured[j],yy[,"juvenile"])
    yy[,"wha"] <- rbinom(n,denominators$focal[j],yy[,"wha"])
    yy
  })
}

v1_component_design <- function(settings, hyps = .V1_HYPOTHESES) {
  # One family of neutral count and length responses, split over H0 and
  # HM for distinct external site predictions. Do not double its mass.
  prior <- setNames(rep(1, length(hyps)),hyps)
  if (all(c("H0","HM") %in% hyps)) prior[c("H0","HM")] <- .5
  prior <- prior/sum(prior)
  do.call(rbind,lapply(hyps, function(h) {
    windows <- if (h %in% c("HA","HX")) settings$windows else 4L
    j <- expand.grid(hyp = h, calendar = settings$calendar, window = windows, stringsAsFactors = FALSE)
    j$prior <- unname(prior[h])/nrow(j)
    j
  }))
}

# Draw from a finite mixture of fitted components. Sampling indices are
# independent of held-out outcomes and shared over the three future years.
v1_mix_nodes <- function(nodes, weights, n, seed) {
  set.seed(seed)
  ix <- v1_pick(weights, n)
  parts <- lapply(split(seq_along(ix),ix), function(j) {
    x <- nodes[[ix[j[1L]]]]
    k <- sample.int(length(x$k), length(j), replace = TRUE)
    lapply(x, function(v) if (is.matrix(v)) v[k,,drop = FALSE] else v[k])
  })
  keys <- names(parts[[1]])
  setNames(lapply(keys,function(nm) {
    p <- lapply(parts,"[[",nm)
    if (is.matrix(p[[1]])) return(do.call(rbind,p))
    unlist(p, use.names = FALSE)
  }),keys)
}
