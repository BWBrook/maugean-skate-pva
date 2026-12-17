# Month boundaries. Start-of-month state, survival, movement, birthdays,
# hatching, laying, end-of-month state. Eggs laid this month face their
# first exposure next month. All density inputs are both sexes without eggs.

baseline_dates <- function(start, n) {
  stopifnot(length(start) == 1L, format(as.Date(start), "%d") == "01",
            length(n) == 1L, is.finite(n), n > 0, n == as.integer(n))
  seq(as.Date(start), by = "month", length.out = n)
}

baseline_rates_ok <- function(step) {
  z <- .V1_ZONES
  a <- step$egg_surv_month_shallow
  b <- step$egg_surv_month_deep
  s <- c(step$juv_surv_th, step$juv_surv_sb, step$juv_surv_wha, step$adult_mult)
  P <- step$transition
  stopifnot(identical(names(a), z), identical(names(b), z),
            length(s) == 4L, length(step$adult_mult) == 1L,
            all(is.finite(c(a, b, s))), min(a, b, s) >= 0, max(a, b, s) <= 1,
            identical(dimnames(P), list(z, z)), min(P) >= 0,
            max(abs(rowSums(P)-1)) < 1e-12)
  invisible(TRUE)
}

baseline_path <- function(ctx, field, response, start = "2026-01-01",
                          fishing = ctx$bundle$params$gillnet_mort_post2024,
                          egg_half = ctx$bundle$params$do_egg_half_surv_pct,
                          juvenile_half = ctx$bundle$params$v1_juv_half_pct,
                          juvenile_mid = .65, egg_band = "5-15m", adult_loss = 0) {
  p <- ctx$bundle$params
  n <- dim(field)[1]
  dates <- baseline_dates(start, n)
  # Reordering whole years and replaying analogues are intentional.
  # A shifted seasonal calendar or ambiguous source cell is not.
  stamp <- dimnames(field)[[1]]
  bands <- dimnames(field)[[3]]
  stopifnot(length(dim(field)) == 3L, identical(dimnames(field)[[2]], .V1_ZONES),
            length(stamp) == n, all(grepl("^[0-9]{4}-[0-9]{2}$", stamp)),
            identical(substr(stamp, 6L, 7L), format(dates, "%m")),
            !anyDuplicated(bands), all(bands %in% c("0-5m","5-15m",">15m")),
            all(c("5-15m", ">15m", egg_band) %in% bands),
            length(egg_band) == 1L, egg_band %in% c("5-15m", "0-5m"),
            all(is.finite(field)), all(field >= 0), length(juvenile_mid) == 1L,
            juvenile_mid >= 0, juvenile_mid <= 1, length(response) == 1L,
            length(egg_half) == 1L, is.finite(egg_half),
            length(juvenile_half) == 1L, is.finite(juvenile_half),
            length(fishing) == 1L, fishing >= 0, fishing < 1,
            length(adult_loss) == 1L, adult_loss >= 0, adult_loss < 1,
            response %in% c("none","egg","juvenile","both","move"),
            adult_loss == 0 || (response == "none" && n >= 4L && format(dates[1], "%m") == "01"))
  mid <- field[, , "5-15m", drop = FALSE]
  deep <- field[, , ">15m", drop = FALSE]
  egg <- function(band) {
    if (!response %in% c("egg","both")) return(matrix(1, n, 3))
    u <- do_survival_modifier(as.numeric(field[, , band]), egg_half, p$do_egg_logistic_slope,
      floor = p$egg_hatch_surv_hypoxic_floor, dt = 1/12, ref_duration_yr = ctx$tau/12)
    matrix(u, n, 3)
  }
  j <- matrix(1, n, 3)
  if (response %in% c("juvenile","both")) {
    j[] <- do_survival_modifier(as.numeric(juvenile_mid*mid + (1-juvenile_mid)*deep),
              juvenile_half, p$do_adult_logistic_slope, floor = .15, dt = 1/12)
  }
  em <- egg(egg_band)
  ed <- egg(">15m")
  g <- (1-fishing)^(1/12)
  steps <- lapply(seq_len(n), function(i) {
    P <- t(ctx$p_disp)
    if (response == "move") {
      w <- ctx$pi*exp(p$v1_move_beta*(mid[i,,1]+deep[i,,1])/2)
      P <- (1-ctx$gamma)*diag(3) + ctx$gamma*matrix(w/sum(w), 3L, 3L, byrow = TRUE)
    }
    dimnames(P) <- list(.V1_ZONES, .V1_ZONES)
    list(egg_surv_month_shallow = setNames(em[i, ], .V1_ZONES),
         egg_surv_month_deep = setNames(ed[i, ], .V1_ZONES),
         juv_surv_th = g*j[i,1], juv_surv_sb = g*j[i,2], juv_surv_wha = g*j[i,3],
         adult_mult = if (i <= 4L) g*(1-adult_loss)^.25 else g, transition = P)
  })
  names(steps) <- as.character(dates)
  steps
}

baseline_stock <- function(v, ctx, n = v$free) {
  # Require the full labelled grid in the frozen state's storage order.
  stopifnot(n > 0, v$free > 0, is.finite(n),
            abs(sum(v$population$mass)-v$free) < 1e-9*max(1, v$free))
  grid <- expand.grid(patch_id = .V1_ZONES, age_months = seq_len(ctx$n)-1L,
                      sex = c("F","M"), mature = c(FALSE, TRUE), stringsAsFactors = FALSE)
  eggs <- expand.grid(patch_id = .V1_ZONES, elapsed_months = seq_len(ctx$tau)-1L,
                      depth_stratum = c("0-15m",">15m"), stringsAsFactors = FALSE)
  check <- function(a,b) {
    stopifnot(nrow(a) == nrow(b), all(is.finite(b$mass)), all(b$mass >= 0))
    for (f in names(a)) stopifnot(identical(a[[f]], b[[f]]))
  }
  check(grid, v$population)
  check(eggs, v$eggs)
  fm <- matrix(v$population$mass * n/v$free, nrow = 3L)
  a <- seq_len(2L*ctx$n)
  m <- fm[, a+2L*ctx$n]
  e <- matrix(v$eggs$mass * n/v$free, nrow = 3L)
  list(date = v$date, fish = m + fm[, a], mature = m, marked = m,
       upper = e[, seq_len(ctx$tau)], deep = e[, ctx$tau + seq_len(ctx$tau)])
}

baseline_measure <- function(x, ctx) {
  c(living = sum(x$fish), mature_n = sum(x$mature), females = sum(x$mature[, seq_len(ctx$n)]),
    young = sum(x$fish[, ctx$age < 48L]), wha = sum(x$fish[3, ]),
    n_capsules = sum(x$upper) + sum(x$deep), marked = sum(x$marked))
}

baseline_project <- function(ctx, init, path, dd = NULL, share = ctx$bundle$params$egg_depth_deep_share,
                             hatch = ctx$schedule$params$H, E = ctx$schedule$params$E,
                             retain = FALSE) {
  # A fresh marking defines survivors of an explicitly selected group.
  # Existing marks are preserved through every subsequent restart.
  p <- ctx$schedule$params
  n <- ctx$n
  tau <- ctx$tau
  dates <- baseline_dates(init$date, length(path)+1L)
  if (!identical(names(path), as.character(dates[-length(dates)])))
    stop("Path must begin at the state date and be monthly without gaps")
  stopifnot(length(path) > 0L, length(share) == 1L, share >= 0, share <= 1,
            length(E) == 1L, is.finite(E), E >= 0, length(hatch) == 1L, hatch >= 0, hatch <= 1,
            is.null(dd) || dd$locus %in% c("fertility", "nursery", "none"),
            identical(dim(init$fish), c(3L, 2L*n)),
            identical(dim(init$mature), dim(init$fish)), identical(dim(init$marked), dim(init$fish)),
            identical(dim(init$upper), c(3L, tau)), identical(dim(init$deep), dim(init$upper)),
            all(init$fish >= init$mature-1e-10), all(init$mature >= init$marked-1e-10),
            min(init$upper, init$deep, init$marked) >= 0)
  mark <- init$marked
  a <- init$fish
  m <- init$mature
  e <- cbind(init$upper, init$deep)
  upper <- seq_len(tau)
  deep <- upper+tau
  last <- c(tau, 2*tau)
  advance <- which(ctx$age < n-1L)
  young <- which(ctx$age < 48L)
  nursery <- which(ctx$age < 24L)
  newborn <- c(1L, n+1L)
  bd <- c(ctx$birth, n+ctx$birth)
  hazard <- rep(ctx$mat_haz[bd], each = 3L)
  h <- hatch^(1/tau)
  stocks <- matrix(NA_real_, length(dates), 7L, dimnames = list(NULL, names(baseline_measure(init, ctx))))
  stocks[1, ] <- baseline_measure(init, ctx)
  flows <- matrix(0, length(dates), 5L,
                  dimnames = list(NULL, c("laid", "hatched", "lost_eggs", "died", "D")))
  flows[1, "D"] <- NA_real_
  if (retain) states <- list(init)
  for (i in seq_along(path)) {
    step <- path[[i]]
    baseline_rates_ok(step)
    P <- t(step$transition)
    jr <- c(step$juv_surv_th, step$juv_surv_sb, step$juv_surv_wha)
    s <- ctx$surv * step$adult_mult
    s[, young] <- ctx$surv[, young] * jr
    d <- if (is.null(dd)) 1 else dd$multiplier(sum(a), dd$K, dd$r0)
    if (identical(dd$locus, "nursery")) s[, nursery] <- s[, nursery] * d^(1/24)
    survived <- a*s
    deaths <- sum(a*(1-s))
    transport <- function(y) {
      out <- matrix(0, 3L, 2L*n)
      out[, advance+1L] <- P %*% y[, advance]
      out
    }
    a <- transport(survived)
    mark <- transport(mark*s)
    m <- transport(m*s)
    m[, bd] <- m[, bd] + (a[, bd] - m[, bd]) * hazard
    q <- h * c(rep(step$egg_surv_month_shallow[.V1_ZONES], tau),
               rep(step$egg_surv_month_deep[.V1_ZONES], tau))
    stopifnot(length(q) == length(e), all(q >= 0 & q <= 1), all(s >= 0 & s <= 1))
    loss <- sum(e*(1-q))
    old <- e*q
    recruits <- rowSums(old[, last])
    a[, newborn] <- tcrossprod(recruits, c(p$female_prob, 1-p$female_prob))
    laid <- rowSums(m[, ctx$birth, drop = FALSE]) * (p$b*E)
    if (identical(dd$locus, "fertility")) laid <- laid*d
    e[, -c(1L,tau+1L)] <- old[, -last]
    e[, c(1L,tau+1L)] <- tcrossprod(laid, c(1-share, share))
    x <- list(date = dates[i+1L], fish = a, mature = m, marked = mark,
              upper = e[, upper], deep = e[, deep])
    stocks[i+1L, ] <- baseline_measure(x, ctx)
    flows[i+1L, ] <- c(sum(laid), sum(recruits), loss, deaths, d)
    tol <- 1e-10*max(1, sum(a), sum(e))
    stopifnot(abs(sum(a)-stocks[i, "living"] + deaths - sum(recruits)) < tol,
              abs(sum(e)-stocks[i, "n_capsules"] + loss + sum(recruits) - sum(laid)) < tol,
              min(a,m,mark,e) >= 0, max(mark-m) < tol, max(m-a) < tol,
              sum(mark) - stocks[i, "marked"] < tol)
    if (retain) states[[i+1L]] <- x
  }
  list(last = x, trace = data.frame(date = dates, stocks, flows),
       states = if (retain) states else NULL)
}
