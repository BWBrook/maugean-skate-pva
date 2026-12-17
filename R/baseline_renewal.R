# Periodic linear low-density life cycle. Types index the zone and the
# first exposure month of a newly laid egg. A parent contributes at most
# once on each birthday. There is no reproduction at hatching.
baseline_kernel <- function(ctx, path, share, H, E) {
  p <- ctx$schedule$params
  tau <- ctx$tau
  n <- length(path)
  stopifnot(n > 0, H > 0, H <= 1, E > 0, share >= 0, share <= 1,
            n %% 12L == 0L, identical(names(path), as.character(baseline_dates(names(path)[1], n))))
  zone <- .V1_ZONES
  mat <- ctx$schedule$female$p_mature
  surv <- ctx$schedule$female$p_surv
  # Columns are origins, rows are destinations. Survival precedes movement.
  em <- vapply(path, function(u) u$egg_surv_month_shallow[zone], numeric(3))
  ed <- vapply(path, function(u) u$egg_surv_month_deep[zone], numeric(3))
  yp <- op <- vector("list", n)
  for (i in seq_len(n)) {
    u <- path[[i]]
    T <- u$transition
    j <- c(u$juv_surv_th, u$juv_surv_sb, u$juv_surv_wha)
    stopifnot(identical(dimnames(T), list(zone, zone)), min(T) >= 0,
              max(abs(rowSums(T)-1)) < 1e-12, min(j, u$adult_mult) >= 0,
              max(j, u$adult_mult) <= 1)
    yp[[i]] <- t(T * j)
    op[[i]] <- t(T * u$adult_mult)
  }
  stopifnot(all(em >= 0 & em <= 1), all(ed >= 0 & ed <= 1))
  K <- matrix(0, 3L*n, 3L*n)
  times <- (seq_len(n + tau + 12L*p$max_age)-1L) %% n + 1L
  ix <- matrix(seq_len(3L*n), 3L, n)
  for (i in seq_len(n)) {
    periods <- times[i+seq_len(tau)-1L]
    # Depth is assigned once at laying. Pool products across depths.
    viability <- (1-share)*apply(em[, periods, drop = FALSE], 1L, prod) +
                        share*apply(ed[, periods, drop = FALSE], 1L, prod)
    U <- diag(p$female_prob*H*viability, 3L)
    for (a in seq_len(p$max_age)) {
      # Natural survival commutes with the other matrices within this year
      # of age. The environmental terms are time- and zone-specific.
      steps <- if (a <= 4L) yp else op
      start <- i + tau + 12L*(a-1L)
      for (t in times[start:(start+11L)]) U <- steps[[t]] %*% U
      U <- U * surv[a]
      rows <- ix[, times[start+12L]]
      cols <- ix[, i]
      K[rows, cols] <- K[rows, cols] + U * (mat[a+1L]*p$b*E)
    }
  }
  K
}

baseline_perron <- function(K, H, E) {
  n <- ncol(K) %/% 3L
  stopifnot(nrow(K) == 3L*n, ncol(K) == 3L*n)
  # The next-generation matrix can be imprimitive. Use the real positive
  # Perron root, not the first of several tied moduli returned by eigen().
  ev <- eigen(K)
  j <- which.max(Re(ev$values))
  rho <- Re(ev$values[j])
  weights <- Re(ev$vectors[, j])
  weights <- weights * (n / sum(weights))
  residual <- max(abs(K %*% weights - weights*rho))
  stopifnot(all(is.finite(K)), all(K >= 0), abs(Im(ev$values[j])) < 1e-9, rho > 0,
            abs(max(Mod(ev$values))-rho) < 1e-9, residual < 1e-8, all(weights > 0))
  list(rho = rho, laying = matrix(weights, nrow = 3L), residual = residual,
       yield = E*H/rho, H_star = H/rho, E_star = E/rho)
}

baseline_nextgen <- function(ctx, path, share = ctx$bundle$params$egg_depth_deep_share,
                             H = ctx$schedule$params$H, E = ctx$schedule$params$E) {
  baseline_perron(baseline_kernel(ctx, path, share, H, E), H, E)
}

# Construct a state at the start of phase one from the periodic laying
# schedule. This forward pass injects prescribed eggs for a full maximum
# life span. The independent free-running check below prescribes no births.
baseline_periodic_stock <- function(ctx, path, laying, share) {
  p <- ctx$schedule$params
  n <- ctx$n
  tau <- ctx$tau
  period <- length(path)
  a <- m <- matrix(0, 3L, 2L*n)
  lo <- hi <- matrix(0, 3L, tau)
  birth <- c(1L, n+1L)
  carry <- setdiff(seq_len(ncol(a)), c(n,2L*n))
  age <- ctx$age
  for (offset in seq.int(-tau-n+1L, 0L)) {
    ix <- 1L + offset %% period
    lo[, 1] <- laying[, ix]*(1-share)
    hi[, 1] <- laying[, ix]*share
    if (offset == 0) break
    step <- path[[ix]]
    lo <- lo * step$egg_surv_month_shallow[.V1_ZONES] * p$H^(1/tau)
    hi <- hi * step$egg_surv_month_deep[.V1_ZONES] * p$H^(1/tau)
    young <- age < 48L
    m <- a * ctx$surv
    m[, young] <- m[, young] * c(step$juv_surv_th, step$juv_surv_sb, step$juv_surv_wha)
    m[, !young] <- m[, !young] * step$adult_mult
    a[, carry+1L] <- t(step$transition) %*% m[,carry]
    a[, birth] <- outer(lo[,tau]+hi[,tau], c(p$female_prob, 1-p$female_prob))
    lo[, -1] <- lo[, -tau]
    hi[, -1] <- hi[, -tau]
  }
  mature <- unlist(lapply(ctx$schedule[c("female","male")], function(s)
    s$p_mature[age[seq_len(n)] %/% 12L + 1L]), use.names = FALSE)
  list(date = as.Date(names(path)[1]), fish = a, mature = sweep(a, 2L, mature, "*"),
       marked = 0*a, upper = lo, deep = hi)
}

baseline_periodic_check <- function(ctx, path, share, result) {
  start <- baseline_periodic_stock(ctx, path, result$laying, share)
  run <- baseline_project(ctx, start, path, share = share, E = result$E_star, retain = TRUE)
  # End of month i deposits eggs whose first exposure phase is i+1.
  supplied <- result$laying[, c(seq_len(length(path)-1L)+1L, 1L)]
  laid <- vapply(run$states[-1L], function(x) x$upper[,1L]+x$deep[,1L], numeric(3))
  stocks <- names(start)[-1L]
  err <- max(abs(supplied-laid), vapply(stocks, function(k)
    max(abs(start[[k]] - run$last[[k]])), numeric(1)))
  stopifnot(is.finite(err), err < 1e-8)
  err
}

baseline_rotate <- function(path, by = 5L) {
  rotated <- path[(seq_along(path)-1L+by) %% length(path)+1L]
  names(rotated) <- names(path)
  rotated
}
