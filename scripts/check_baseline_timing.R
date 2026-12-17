# Follow-up after finding a near-unit complex pair in the planned stability test.
# A separate nonlinear update and numerical Jacobian. At deposition, split the
# cohort over 6, 7 and 8 month incubation times with identical cumulative H.
source("scripts/baseline_setup.R")
source("R/baseline_regulation.R")
write <- baseline_arg()
b <- load_skate_parameters()
eq <- read.csv(file.path(baseline_dir, "equilibria.csv"))
fish_shock <- subset(read.csv(file.path(baseline_dir, "recovery.csv")), shock == "fish")

duration_test <- function(i, life, tail_share) {
  z <- eq[i, ]
  stopifnot(tail_share >= 0, tail_share < .5, z$id == i)
  duration <- if (tail_share == 0) 7L else 6:8
  shares <- if (tail_share == 0) 1 else c(tail_share, 1-2*tail_share, tail_share)
  K <- b$params$k_harbour_free_swimming
  stopifnot(abs(sum(shares*duration)-7) < 1e-12)
  p <- life$s$params
  n <- 12L*z$cap + 1L
  ages <- seq_len(n)-1L
  mothers <- 12L*seq_len(z$cap) + 1L
  clutch <- life$s$female$p_mature[-1] * p$b * p$E
  sex <- c(p$female_prob, 1-p$female_prob)
  by_age <- vapply(life$s[c("female","male")], function(s)
    s$p_surv[ages%/%12L+1L]^(1/12), numeric(n))
  dd <- function(q) switch(z$curve, BH = 1/(1 + q*(z$R0 - 1)),
                            Ricker = exp(-log(z$R0)*q), none = 1)
  survival <- function(d) {
    y <- by_age
    if (z$locus == "nursery") y[1:24, ] <- by_age[1:24, ] * d^(1/24)
    y
  }
  surv <- survival(dd(1))
  fish <- rbind(sex, sweep(apply(surv[-n, ], 2, cumprod), 2L, sex, "*"))
  fish <- fish*K/sum(fish)
  stock <- as.numeric(fish)
  adult <- seq_along(stock)
  eggs <- 2*n + seq_len(sum(duration))
  first <- head(c(1L, 1L+cumsum(duration)), -1L)
  last <- cumsum(duration)
  q <- p$H^(1/duration)
  months <- sequence(duration) - 1L
  eggs0 <- sum(fish[1, ])/p$H * rep(shares, duration) * rep(q,duration)^months
  x0 <- c(stock, eggs0)
  step <- function(x) {
    current <- matrix(x[adult], n, 2L)
    d <- dd(sum(current)/K)
    raised <- current * survival(d)
    old <- x[eggs] * rep(q, duration)
    aged <- rbind(sex*sum(old[last]), raised[-n, ])
    laid <- sum(aged[mothers, 1L] * clutch)
    if (z$locus == "fertility") laid <- laid*d
    queue <- c(0, head(old, -1))
    queue[first] <- laid*shares
    c(aged, queue)
  }
  stopifnot(max(abs(step(x0)-x0)) < 1e-8)
  # Central differences in individual counts, with no analytic derivative.
  jac <- vapply(seq_along(x0), function(j) {
    plus <- minus <- x0
    plus[j] <- plus[j] + .01
    minus[j] <- minus[j] - .01
    (step(plus) - step(minus))/.02
  }, numeric(length(x0)))
  eig <- eigen(jac, only.values = TRUE)$values
  lead <- eig[which.max(Mod(eig))]
  rho <- Mod(lead)^12
  if (tail_share == 0) stopifnot(abs(rho - z$rho_year) < 1e-7)
  x <- x0
  x[adult] <- x[adult]/2
  for (t in seq_len(12L*b$params$horizon_years)) x <- step(x)
  free <- sum(x[adult]) / K
  mature <- sum(x[seq_len(n)]*life$mature) / z$mature_f
  delta <- c(free, mature) - unlist(fish_shock[fish_shock$id == i, c("free_27", "mature_f_27")])
  if (tail_share == 0) stopifnot(max(abs(delta)) < 1e-10)
  data.frame(id = i, tail_share, sd_months = sqrt(2*tail_share),
             rho_year = rho, angle_month = abs(Arg(lead)),
             free_27 = free, mature_f_27 = mature)
}
rows <- list()
for (i in seq_len(nrow(eq))) {
  z <- eq[i, ]
  l <- baseline_life(b, z$cap, z$maturity, z$mortality, z$level)
  for (share in c(0, .005, .125))
    rows[[length(rows)+1L]] <- duration_test(i, l, share)
}
baseline_table(do.call(rbind, rows), "duration-stability", write, tol = 1e-7)
