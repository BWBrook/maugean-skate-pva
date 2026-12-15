#!/usr/bin/env Rscript
# Physical sensitivity after review. Check mixing, offset semantics,
# non-habitat saturation caps and the time scale of the response.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_oxygen.R")
v1_lock_check()
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args)||identical(args,"--export"))
ctx <- v1_context()
p <- ctx$bundle$params
root <- "docs/evidence/v1-oxygen"
store_check <- function(x,name) {
  path <- file.path(root,paste0(name,".csv"))
  if (length(args)) write.csv(x,path,row.names=FALSE)
  stopifnot(isTRUE(all.equal(x,read.csv(path),check.attributes=FALSE,tolerance=1e-9)))
}
# Fixed temperature, fixed recharge state, no random anomaly. Decay
# between two initially different inventories under the same forcings
# recovers the rate without a reference to the steady-state solution.
V <- c(.55,.25,.20)
P <- c(.70,.15,.15)
sat <- .sat_mass_tonnes(.65e9,30.25,15)
drop <- p$do_farm_attributable_frac*(p$do_baseline_pre2009_pct-p$do_degraded_2014_2022_pct)
run <- function(basis,model) {
  demand <- if (basis=="imas_epa") p$aquaculture_o2_demand_tpd else 4.85
  open <- model=="O4_open"
  id <- substr(model,1,2)
  ti <- v1_constant_step(recharge=open)
  rate <- demand/(sat*drop/100)
  tau <- 1/(rate+if (open) .018 else 0)
  step <- function(s,dt,cut,flow,eta,w) {
    pars <- p
    pars$mhop_effective_efficiency <- eta
    pars$o2_plume_habitat_overlap <- w
    r <- simulate_harbour_oxygen(ti,s,id,basis,
          list(farm_load_cut_frac=cut,o2_inject_tpd=flow),pars,dt)
    stopifnot(abs(r$ledger$o2_mass_closure_err_t)<1e-8)
    r
  }
  if (id=="O4") {
    perturb <- function(x) {
      step(list(o2_deep_t=sat*x),1/12,0,0,1,1)$state_phys$o2_deep_t
    }
    ratio <- (perturb(.4)-perturb(.3))/(.1*sat)
    tau_measured <- -(365.25/12)/log(ratio)
    stopifnot(abs(tau-tau_measured)<1e-8)
  } else tau_measured <- NA_real_
  settle <- function(cut=0,flow=0,eta=1,w=.35) {
    s <- list(sed_load_frac=1-cut)
    d <- rep(Inf,3L)
    for (k in 1:100) {
      r <- step(s,1,cut,flow,eta,w)
      new <- r$do_mat[,3]
      if (max(abs(new-d))<1e-11) return(r)
      d <- new
      s <- r$state_phys
    }
    stop("Equilibration failed")
  }
  zero <- settle()
  cut <- settle(cut=.5)
  change <- cut$do_mat[,3]-zero$do_mat[,3]
  expect <- if (id=="O4") .5*drop*tau*rate else .5*drop
  stopifnot(max(abs(change-expect))<1e-9)
  # The first row just reproduces the original arithmetic. Treating
  # eta as a distinct retention probability needs independent evidence.
  cases <- data.frame(label=c("legacy","explicit_losses","upper","high_input"),
     flow=c(rep(p$aquaculture_o2_demand_tpd,3),14),
     eta=c(p$mhop_effective_efficiency,1,1,1),
     overlap=c(rep(p$o2_plume_habitat_overlap,2),rep(v1_limits(ctx,"o2_plume_habitat_overlap")[2],2)))
  do.call(rbind,lapply(seq_len(nrow(cases)),function(i) {
    a <- cases[i,]
    out <- settle(flow=a$flow,eta=a$eta,w=a$overlap)
    difference <- out$do_mat[,3]-zero$do_mat[,3]
    flux <- out$ledger$o2_habitat_eff_tpd/demand
    local <- flux*P/V
    realised <- .5*difference/change
    pred <- if (id=="O3") pmin(local,1) else local
    # For these particular states, neither temperature-dependent saturation
    # cap nor the oxygen floor binds in O4. O3 truncates net load at zero.
    stopifnot(max(abs(realised-pred))<1e-8,
              max(abs(out$do_mat[,2]-zero$do_mat[,2]))<1e-10)
    data.frame(model=model,demand=basis,demand_tpd=demand,a,
        mixing_days=if (id=="O4") 1/rate else NA_real_,relaxation_days=tau_measured,
        half_cut_deep_gain=mean(change),flux_fraction=flux,th_flux_ratio=local[1],
        th_saturation_ratio=unname(realised[1]),th_deep_gain=unname(difference[1]))
  }))
}
x <- do.call(rbind,lapply(c("imas_epa","wallis_lower"),function(d)
     do.call(rbind,lapply(c("O3","O4_closed","O4_open"),function(m) run(d,m)))))
rownames(x) <- NULL
stopifnot(nrow(x)==24L,max(x$th_flux_ratio)>1,
          max(x$th_saturation_ratio[x$model=="O3"])<=1+1e-10)
store_check(x,"physical-scope")
print(subset(x,label=="legacy"|label=="high_input",
    select=c(model,demand,label,relaxation_days,half_cut_deep_gain,th_flux_ratio,th_saturation_ratio)),
    row.names=FALSE,digits=4)

# Trace the measured layers through the handoff boundary. The 2024-25
# methods differ across zones and must not be called a single sonde series.
history <- read.csv("data/historical-forcing-monthly-2011-2025.csv")
tail <- subset(history,year*100+month>=202408 & zone %in% .V1_ZONES & depth_stratum!="0-5m")
stopifnot(nrow(tail)==102L,all(table(tail$zone,tail$depth_stratum)==17L),
          sum(tail$primary_sat_source=="direct_epa_pct_150426")==34L,
          sum(tail$primary_sat_source=="bemp_bk_zone_depth_calibrated")==68L,
          all(tail$do_pct_conversion_se[tail$primary_sat_source=="bemp_bk_zone_depth_calibrated"]>0))
print(table(tail$zone,tail$primary_sat_source))
cat("Verified two initial inventories per O4 setting, 24 physical checks and 102 late exposure cells.\n")
