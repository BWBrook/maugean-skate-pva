# Mechanism-free count benchmarks. Both share the same exposure law, NB
# size grid and 2014 log-rate scale as the population models. No outcomes
# other than the filtered catch counts enter their training or scoring.
v1_baseline <- function(ctx, s, kind = c("constant","walk"), settings = v1_settings(ctx),
                        n = 0L, seed = 49003L, dx = .05) {
  kind <- match.arg(kind)
  stopifnot(identical(s$year,.V1_YEARS[.V1_TRAIN]) || identical(s$year,.V1_YEARS))
  if (n > 0L) stopifnot(identical(s$year,.V1_YEARS[.V1_TRAIN]))
  grid <- expand.grid(delta = settings$delta, k = settings$k,
                      sigma = if (kind == "walk") settings$rw else 0)
  log_ev <- numeric(nrow(grid))
  filters <- vector("list",nrow(grid))
  x <- seq(-24,19,by = dx)
  ages <- diff(s$year)
  for (vol in unique(grid$sigma)) {
    if (vol > 0) {
      # 2014 starts at exactly the same quadrature points as the constant
      # comparator. The walk thereafter diffuses without a rate floor/cap.
      transitions <- list(dnorm(outer(log(settings$rate),x,"-"),sd = sqrt(ages[1])*vol)*dx,
                          dnorm(outer(x,x,"-"),sd = vol)*dx)
      stopifnot(all(tail(ages,-1L) == 1L))
    }
    for (j in which(grid$sigma == vol)) {
      off <- v1_exposure(ctx,grid$delta[j])
      z <- log(settings$rate)
      prob <- rep(1/length(z),length(z))
      for (i in seq_len(nrow(s))) {
        if (vol > 0 && i > 1L) {
          prob <- as.numeric(prob %*% transitions[[if (i == 2L) 1L else 2L]])
          if (abs(sum(prob)-1) > 1e-9) stop("Random walk state grid too narrow or coarse")
          z <- x
        }
        g <- prob*dnbinom(s$count[i], size = grid$k[j],mu = off[i]*exp(z))
        b <- sum(g)
        if (b <= 0 || !is.finite(b)) stop("Count filter underflow")
        log_ev[j] <- log_ev[j]+log(b)
        prob <- g/b
      }
      filters[[j]] <- prob
    }
  }
  weights <- v1_softmax(log_ev)
  ans <- list(hyp = kind, log_ev = v1_logsum(log_ev)-log(nrow(grid)),
              grid = cbind(grid,log_ev,weight = weights))
  if (n) {
    set.seed(seed)
    node <- v1_pick(weights,n)
    draws <- matrix(NA_real_,n,length(.V1_TEST))
    for (ix in split(seq_along(node),node)) {
      k <- node[ix[1]]
      state <- z[v1_pick(filters[[k]],length(ix))]
      off <- v1_exposure(ctx,grid$delta[k])
      for (j in seq_along(.V1_TEST)) {
        if (kind == "walk") state <- state+rnorm(length(ix),sd = grid$sigma[k])
        draws[ix,j] <- rnbinom(length(ix),size = grid$k[k],mu = off[.V1_TEST[j]]*exp(state))
      }
    }
    ans$draws <- draws
  }
  ans
}
