# Diagnostic extension. Split eggs at laying among durations. Conditional
# on duration, both benign survival and the chronic dose at constant oxygen
# apply once over that duration. Adult schedules are independent of duration.
baseline_mixture <- function(ctx, field, response, juvenile_half, varying, verify = FALSE) {
  p <- ctx$schedule$params
  share <- ctx$bundle$params$egg_depth_deep_share
  months <- if (varying) c(6L, 7L, 8L) else 7L
  w <- if (varying) c(.125, .75, .125) else 1
  stopifnot(abs(sum(months*w)-7) < 1e-12, length(months) == length(w))
  y <- lapply(months, function(k) {
    x <- ctx
    x$tau <- k
    path <- baseline_path(x, field, response, juvenile_half = juvenile_half)
    list(x = x, path = path, K = baseline_kernel(x, path, share, p$H, p$E))
  })
  # All new eggs receive the same duration lottery, independent of their dam.
  K <- Reduce("+", lapply(seq_along(w), function(i) w[i]*y[[i]]$K))
  result <- baseline_perron(K, p$H, p$E)
  if (verify) result$cycle <- baseline_mixture_cycle(y, w, share, result)
  result
}

# The separate month-by-month calculation tracks animals by their own
# incubation duration. Pool their eggs before allocating the offspring.
baseline_mixture_cycle <- function(y, w, share, result) {
  states <- lapply(seq_along(y), function(i)
    baseline_periodic_stock(y[[i]]$x, y[[i]]$path, w[i]*result$laying, share))
  start <- states
  n <- ncol(result$laying)
  gap <- 0
  for (t in seq_len(n)) {
    for (i in seq_along(states)) {
      z <- baseline_project(y[[i]]$x, states[[i]], y[[i]]$path[t],
                            share = share, E = result$E_star)
      states[[i]] <- z$last
    }
    total <- Reduce("+", lapply(states, function(x) x$upper[,1]+x$deep[,1]))
    gap <- max(gap, abs(total - result$laying[, t %% n + 1L]))
    for (i in seq_along(states)) {
      states[[i]]$upper[,1] <- total*w[i]*(1-share)
      states[[i]]$deep[,1] <- total*w[i]*share
    }
  }
  for (i in seq_along(states)) for (k in names(states[[i]])[-1L])
    gap <- max(gap, abs(states[[i]][[k]] - start[[i]][[k]]))
  stopifnot(gap < 1e-8)
  gap
}

baseline_midpoint <- function(x, field, response, varying) {
  limits <- v1_limits(x, "v1_juv_half_pct")
  # Increasing the midpoint weakens juvenile survival monotonically at
  # every finite exposure. Check that the requested root is bracketed.
  f <- function(h) baseline_mixture(x, field, response, h, varying)$rho - 1
  left <- f(limits[1])
  right <- f(limits[2])
  stopifnot(left >= right)
  if (left < 0 || right > 0) {
    return(data.frame(lower_rho = left+1, upper_rho = right+1,
                      midpoint = NA_real_, root_error = NA_real_, cycle_error = NA_real_))
  }
  h <- uniroot(f, limits, f.lower = left, f.upper = right, tol = 1e-7)$root
  result <- baseline_mixture(x, field, response, h, varying, verify = TRUE)
  err <- abs(result$rho-1)
  stopifnot(err < 1e-7)
  data.frame(lower_rho = left+1, upper_rho = right+1,
             midpoint = h, root_error = err, cycle_error = result$cycle)
}
