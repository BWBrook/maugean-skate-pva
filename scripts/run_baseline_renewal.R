source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_renewal.R")
write <- baseline_arg()
ctx <- baseline_context()
p <- ctx$bundle$params
length_ctx <- .build_v1_static_context(ctx$bundle, ctx$forcing, maturity_col = "p_mature_vbgf")
panels <- baseline_panels(ctx)
range_of <- function(key) v1_limits(ctx, key)
records <- list()

evaluate <- function(field, panel, series, response, scenario = "reference",
                     x = ctx, share = p$egg_depth_deep_share, egg_band = "5-15m",
                     juvenile_mid = .65, egg_half = p$do_egg_half_surv_pct,
                     juvenile_half = p$v1_juv_half_pct, adult_loss = 0,
                     fishing = p$gillnet_mort_post2024, extra_checks = FALSE) {
  path <- baseline_path(x, field, response, fishing = fishing, egg_half = egg_half,
                        juvenile_half = juvenile_half, juvenile_mid = juvenile_mid,
                        egg_band = egg_band, adult_loss = adult_loss)
  a <- baseline_nextgen(x, path, share)
  error <- baseline_periodic_check(x, path, share, a)
  if (extra_checks) {
    other <- baseline_nextgen(x, baseline_rotate(path), share)
    reallocated <- baseline_nextgen(x, path, share, H = x$schedule$params$H/2,
                                   E = 2*x$schedule$params$E)
    stopifnot(abs(other$rho-a$rho) < 1e-9, abs(reallocated$rho-a$rho) < 1e-9)
  }
  if (response == "none" && adult_loss == 0) {
    f <- x$schedule$female
    surv <- head(f$p_surv, -1L)*(1-fishing)
    expected <- sum(c(1,cumprod(surv))*f$daughters_per_female)
    stopifnot(abs(a$rho-expected) < 1e-9)
  }
  data.frame(panel, series, months = length(path), response, scenario, maturity = x$maturity_col,
    fishing, adult_loss, egg_band, share_deep = share, juvenile_mid, egg_half, juvenile_half,
    rho = a$rho, yield_star = a$yield, H_star = a$H_star, E_star = a$E_star,
    above_H_range = a$H_star > max(range_of("egg_hatch_surv_benign")),
    H_impossible = a$H_star > 1, perron_error = a$residual, cycle_error = error)
}
# All three panel contrasts and the two common-period observations use
# identical calendar windows within each comparison.
for (panel in names(panels)) {
  field <- panels[[panel]]
  year <- as.integer(substr(dimnames(field)[[1]], 1, 4))
  calendar <- rep(1:12, length(unique(year)))
  reverse <- order(-year, calendar)
  mean_field <- field[1:12, , ]
  for (i in 1:12) mean_field[i, , ] <- apply(field[calendar == i, , ], 2:3, mean)
  for (response in c("none","egg","juvenile","both")) {
    record <- function(profile, series, ...) {
      records[[length(records)+1L]] <<- evaluate(profile, panel, series, response, ...)
    }
    record(field, "chronological", extra_checks = TRUE)
    record(mean_field, "monthly_means")
    record(field[reverse, , ], "reverse_years")
    record(field, "chronological", "length_maturity", x = length_ctx)
    if (panel == "direct") {
      for (start in min(year):(max(year)-2L)) {
        rows <- year >= start & year <= start+2L
        record(field[rows, , ], paste0(start, "-", start+2L))
      }
      record(field, "chronological", "no_fishing", fishing = 0)
    }
    if (response == "egg") {
      bounds <- range_of("egg_depth_deep_share")
      record(field, "chronological", "less_deep", share = min(bounds))
      record(field, "chronological", "more_deep", share = max(bounds))
      if (panel == "direct")
        record(field, "chronological", "upper_0_5m", egg_band = "0-5m")
      bounds <- range_of("do_egg_half_surv_pct")
      record(field, "chronological", "low_midpoint", egg_half = min(bounds))
      record(field, "chronological", "high_midpoint", egg_half = max(bounds))
    }
    if (response == "juvenile") {
      record(field, "chronological", "equal_layers", juvenile_mid = .5)
      record(field, "chronological", "more_deep", juvenile_mid = .35)
      bounds <- range_of("v1_juv_half_pct")
      record(field, "chronological", "low_midpoint", juvenile_half = min(bounds))
      record(field, "chronological", "high_midpoint", juvenile_half = max(bounds))
    }
  }
}
# Additional conditional loss is applied alone. Only interval length is
# taken from the profile series below. Its numerical values are unused.
for (years in c(3L, 6L, 12L)) {
  records[[length(records)+1L]] <- evaluate(panels$direct[seq_len(12L*years), , ],
    "pulse", paste0("every_", years, "_years"), "none", "older_loss",
    adult_loss = p$v1_acute_excess, extra_checks = TRUE)
}
z <- do.call(rbind, records)
stopifnot(!anyDuplicated(z[c("panel","series","response","scenario")]),
          all(z$rho > 0), all(z$cycle_error < 1e-8))
base <- subset(z, response == "none" & scenario == "reference")
stopifnot(diff(range(base$yield_star)) < 1e-9,
          all(subset(z, scenario == "reference")$yield_star >= min(base$yield_star)-1e-10))
baseline_table(z, "renewal", write)

# Diagnostic added after the regulated trajectories. With density held
# fixed, every reproductive path receives the same factor D. Confirm
# this by editing the two annual survival entries or each laying pulse,
# then closing the periodic stock under those adjusted rates.
joint <- subset(z, response == "both" & panel == "direct" & series == "chronological" &
                scenario == "reference")
stopifnot(nrow(joint) == 1L)
r <- ctx$mlt$R0
rho <- joint$rho
q <- c(BH = (rho-1)/(r-1), Ricker = log(rho)/log(r))
at_half <- c(BH = rho*OpenPVA::beverton_holt_multiplier(.5, 1, r),
             Ricker = rho*OpenPVA::ricker_multiplier(.5, 1, r))
stopifnot(abs(rho*OpenPVA::beverton_holt_multiplier(q[1], 1, r)-1) < 1e-10,
          abs(rho*OpenPVA::ricker_multiplier(q[2], 1, r)-1) < 1e-10)
path <- baseline_path(ctx, panels$direct, "both")
for (fixed in c("fertility","nursery")) {
  mod <- ctx
  if (fixed == "fertility") {
    mod$schedule$params$E <- ctx$schedule$params$E / rho
  } else {
    mod$schedule$female$p_surv[1:2] <- ctx$schedule$female$p_surv[1:2] / sqrt(rho)
    mod$surv[, ctx$age < 24L] <- ctx$surv[, ctx$age < 24L] / rho^(1/24)
  }
  adjusted <- baseline_nextgen(mod, path)
  stopifnot(abs(adjusted$rho - 1) < 1e-10)
  baseline_periodic_check(mod, path, p$egg_depth_deep_share, adjusted)
}
print(data.frame(fixed_ratio_at_replacement = q, rho_if_fixed_at_half = at_half))
