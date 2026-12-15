#!/usr/bin/env Rscript
# Independent small, synthetic-only checks for the frozen forecast and scoring code.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly = TRUE)
small <- !"--full" %in% args
ctx <- v1_context()
RNGkind("Mersenne-Twister","Inversion","Rejection")
gens <- v1_power_cases(ctx)
cfg <- v1_analysis_config(ctx)
settings <- v1_settings(ctx)
stopifnot(identical(settings$k, c(2,6,20)), identical(settings$phi_j,c(20,80,Inf)),
          identical(settings$delta,c(0,.5,1)), identical(settings$windows,c(4L,7L,12L)),
          max(abs(v1_exposure(ctx,1) - ctx$exposure)) < 1e-12,
          max(abs(v1_exposure(ctx,0)/ctx$survey_eff$cpue_deployments -
                  ctx$survey_eff$mean_soak_hours[1])) < 1e-12,
          max(abs(v1_exposure(ctx,.5)^2/v1_exposure(ctx,0)/v1_exposure(ctx,1)-1)) < 1e-12)
for (window in settings$windows) {
  s <- v1_tag_survival(ctx,.4,window)
  s0 <- v1_tag_survival(ctx,0,window)
  stopifnot(abs(prod(s)/prod(s0)-.6) < 1e-12, abs(prod(s0)-.695) < 1e-12)
  if (window == 12L) stopifnot(diff(range(log(s)/.v1_days)) < 1e-14)
  for (age in c(10,13,17)) {
    b <- ctx$bundle
    b$params$max_age <- age
    z <- .build_v1_static_context(b,ctx$forcing,longevity_mode = "m_cy_updated")
    a <- v1_predict(z, v1_point(z,"HX",pulse = 1,excess = .4),cfg,window)
    p <- v1_predict(z, v1_point(z,"HX",pulse = 3,excess = .4),cfg,window)
    stopifnot(identical(a$tel,s), identical(a$tel,p$tel), p$n14["all"] > a$n14["all"])
  }
}
cat("Exposure and tagged survival checks passed for all windows, caps and pulse treatments\n")

# Check the tangent screen against an exhaustive likelihood search, including
# every row discarded by the screen and all synthetic misspecifications.
libs <- setNames(lapply(.V1_HYPOTHESES, function(h)
  v1_prepare_profile(v1_analysis_library(ctx,h,small=small))), .V1_HYPOTHESES)
v1_assert_neutral(libs$H0,libs$HM)
for (h in names(libs)) {
  lib <- libs[[h]]
  for (i in seq_along(gens)) {
    d <- v1_rep(ctx,gens[[i]],650034L+i)
    best <- v1_profile(lib,d)
    direct <- v1_profile_exact(lib,d)
    upper <- v1_profile_bound(lib,d)
    ll <- v1_blocks(lib,d)$joint + v1_nb_profile(lib$mu,d$survey$count,lib$cfg$size,lib$rate_bounds)$loglik
    stopifnot(isTRUE(all.equal(direct,best,tolerance=1e-9)), min(upper-ll) >= -1e-7)
  }
}
cat("Screen and exhaustive profile agree for", length(libs)*length(gens),"cases on",
    sum(vapply(libs,function(x)nrow(x$z),integer(1))),"structural nodes per survey set\n")

# Direct comparison against the independent cached conditional likelihood.
d <- v1_rep(ctx,gens$HA,6241744L)
tr <- v1_fold(d,"train")
te <- v1_fold(d,"test")
f <- settings
f$delta <- 1
f$k <- cfg$size
f$phi_j <- cfg$phi_j
for (x in list(tr,d)) {
  for (h in c("HA","HQ")) {
    lib <- libs[[h]]
    a <- v1_marginal(ctx,lib,x,f)
    b <- v1_posterior(v1_cache(lib,length(f$rate)),x,retain = FALSE)
    stopifnot(abs(a$log_ev-b$log_ev) < 1e-9,max(abs(a$weights-b$weights)) < 1e-9)
  }
}
# Enumerate global nuisance choices and the rate as a further scalar check.
lib <- libs$HA
a <- v1_marginal(ctx,lib,d,settings)
ss <- d$survey
for (i in unique(c(1,which.max(a$weights),nrow(lib$z)))) {
  pred <- v1_row(lib,i)
  expected <- pred$vulnerable/pred$vulnerable[1]
  y <- ss$juvenile
  m <- ss$measured
  p <- pred$juvenile
  size <- vapply(settings$phi_j,function(phi) {
    if (is.infinite(phi)) return(sum(dbinom(y,m,p,log = TRUE)))
    sum(lchoose(m,y) + lbeta(y+phi*p,m-y+phi*(1-p))-lbeta(phi*p,phi*(1-p)))
  },numeric(1))
  count <- unlist(lapply(settings$delta,function(delta)
    lapply(settings$k,function(k) vapply(settings$rate,function(rate)
      sum(dnbinom(ss$count,size=k,mu=expected*rate*v1_exposure(ctx,delta),log=TRUE)),numeric(1)))))
  tag <- sum(log(pred$tel)/.v1_days*d$tel$alive_days + log1p(-pred$tel^(1/.v1_days))*d$tel$failures)
  stopifnot(abs(a$loglik[i]-v1_logmean(count)-v1_logmean(size)-tag) < 1e-8)
}
cat("Conditional likelihood, explicit nuisance integration and cached offsets agree\n")

for (x in list(tr,d)) {
  a <- v1_baseline(ctx,x$survey,"walk",dx=.05)
  b <- v1_baseline(ctx,x$survey,"walk",dx=.025)
  stopifnot(max(abs(a$grid$log_ev-b$grid$log_ev)) < 1e-9)
  base <- v1_baseline(ctx,x$survey,"constant",settings)
  ss <- x$survey
  g <- base$grid
  for (i in seq_len(nrow(g))) {
    off <- v1_exposure(ctx,g$delta[i])[seq_len(nrow(ss))]
    ll <- vapply(settings$rate,function(r) sum(dnbinom(ss$count,size=g$k[i],mu=off*r,log=TRUE)),numeric(1))
    stopifnot(abs(v1_logmean(ll)-g$log_ev[i]) < 1e-10)
  }
}
cat("Random walk grid halving and direct constant-rate checks passed\n")

# Forecast a synthetic three-year block without its realized denominators.
# Replace every held-out field. Replay with a different worker count.
f <- v1_settings(ctx,33L)
f$calendar <- "central"
f$windows <- c(4L,7L)
other <- d
other$survey[.V1_TEST,-1L] <- 0
m <- v1_run_components(ctx,tr,f,small=TRUE,n=512L)
replay <- v1_run_components(ctx,v1_fold(other,"train"),f,small=TRUE,n=512L,
                             workers=if (.Platform$OS.type == "windows") 1L else 2L)
stopifnot(identical(m,replay))
nodes <- v1_forecasts(m,2048L)
before <- v1_forecast_table(nodes)
after <- v1_forecast_table(nodes,te)
stopifnot(identical(before$p50[before$metric=="count"],after$p50[after$metric=="count"]))
full <- v1_run_components(ctx,d,f,small=TRUE)
score <- v1_block_scores(m,full)
a <- v1_aggregate_evidence(full)
stopifnot(max(abs(tapply(a$post,a$branch,sum)-1)) < 1e-9,
          abs(diff(score$joint[score$model %in% c("H0","HM")])) < 1e-9,
          abs(score$joint[score$model=="mixture"]-v1_logsum(log(full$design$prior)+full$design$log_ev)+
              v1_logsum(log(m$design$prior)+m$design$log_ev)) < 1e-9)
cat("Training isolation, worker invariance and exact held-block scoring passed\n")

# Check the eleven-census and ten-interval definitions against a trajectory
# with known slope. Check the two Chao branches share the same scale draw.
y <- 2000 * 1.04^(0:10)
aa <- cbind(all=y*2,mature=y,female=y*.52,survivors=c(y[1:10]*.75,NA))
rownames(aa) <- 2014:2024
t <- v1_demographic_targets(list(annual=aa,n14=c(all=8,gear=2)),"all")
stopifnot(max(abs(unname(t)-c(mean(y)/8,y[6]/8,.52*mean(y)/8,1.04,1.04,.75))) < 1e-10)
atoms <- v1_atoms(full)
qs <- v1_freeze_summaries(ctx,atoms)
draws <- v1_freeze_draws(ctx,atoms,128L)
stopifnot(nrow(qs)==288,all(qs$p05<=qs$p50),all(qs$p50<=qs$p95),
          max(abs(v1_chao_quantile(ctx,1,1,c(.025,.975),TRUE)-v1_limits(ctx,"n0_2014_free_swimming"))) < 1e-5)
for (h in draws) for (x in h) {
  stopifnot(max(abs(x$adult_arithmetic_all/x$adult_arithmetic_gear-
                    x$female_arithmetic_all/x$female_arithmetic_gear)) < 1e-12)
}
cat("Trend, scale, mature survival, paired targets and prior/posterior summaries passed\n")
