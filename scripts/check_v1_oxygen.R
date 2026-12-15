#!/usr/bin/env Rscript
# Structural checks of O1-O4 and comparison with pre-injection oxygen
# profiles. The default only reads public inputs and stored summaries.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_oxygen.R")
v1_lock_check()
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
root <- "docs/evidence/v1-oxygen"
tab <- function(x,name) {
  path <- file.path(root,paste0(name,".csv"))
  if (length(args)) write.csv(x,path,row.names=FALSE)
  y <- read.csv(path)
  stopifnot(identical(names(x),names(y)),nrow(x)==nrow(y),
            isTRUE(all.equal(y,x,tolerance=1e-10,check.attributes=FALSE)))
}
ctx <- v1_context()
p <- ctx$bundle$params
z <- read.csv(file.path(root,"matched-profiles.csv"))
panels <- v1_profile_panels(ctx,z)
stopifnot(dim(panels$day_layers)[1]==58L,dim(panels$month_layers)[1]==121L,
          dim(panels$month_10m_25m)[1]==120L)
# Month dates must be firsts. Daily selections are unique by month.
stopifnot(all(substr(z$date[z$period=="month"],9,10)=="01"))
for (a in panels) {
  stopifnot(min(a)>0,max(a)<100)
  # Idempotence and invariance of layer means for the constrained field.
  c1 <- v1_shared_contrast(a)
  c2 <- v1_shared_contrast(c1)
  stopifnot(max(abs(c1-c2))<1e-10, sum((a-c1)^2)<=sum(sweep(a,c(1,3),apply(a,c(1,3),mean),"-")^2)+1e-8)
}
synthetic <- v1_synthetic_oxygen(ctx)
ledger <- v1_inventory_check(ctx)
offset <- v1_offset_check(ctx)
pair <- v1_layer_summary(panels)
dose <- v1_dose_differences(panels,ctx)
s <- v1_dose_summary(dose)
# A second calculation uses the historical V1 response and explicit
# geographic and calendar lookups. Test every original window.
d <- v1_layer_dose(panels$original,ctx)
weights <- v1_egg_multipliers(ctx,p$do_egg_half_surv_pct)
stopifnot(sum(d$metric=="hatch")==3L*138L,sum(d$metric=="juvenile_modifier")==3L*133L)
dates <- format(ctx$forcing$dates,"%Y-%m")
for (i in seq_len(nrow(d))) {
  j <- match(d$zone[i],.V1_ZONES)
  k <- match(d$first[i],dates):match(d$last[i],dates)
  if (d$metric[i]=="hatch") {
    stopifnot(length(k)==7L)
    h <- p$egg_depth_deep_share
    u <- ((1-h)*prod(weights$mid[k,j])+h*prod(weights$deep[k,j]))*p$egg_hatch_surv_benign
  } else {
    stopifnot(length(k)==12L)
    x <- .65*ctx$mid[k,j]+.35*ctx$deep[k,j]
    u <- exp(mean(log(.15+.85*plogis((x-p$v1_juv_half_pct)*p$do_adult_logistic_slope))))
  }
  stopifnot(abs(u-d$value[i])<1e-12)
}
# Interpolate deposition shares as a mixture of products, never as
# a product of monthly mixtures in cells occupied by immobile eggs.
h <- subset(dose,metric=="hatch")
keys <- c("panel","first","last","zone")
shares <- sort(unique(h$deep_share))
ix <- lapply(shares,function(x) h[h$deep_share==x,])
for (k in c(1L,3L))
  stopifnot(all(ix[[2]][keys]==ix[[k]][keys]))
r <- diff(shares)[1]/diff(range(shares))
stopifnot(length(ix)==3, max(abs(ix[[2]]$delta-(1-r)*ix[[1]]$delta-r*ix[[3]]$delta))<1e-12)
# The missing month at 25 m must exclude all windows that cross it.
for (which_panel in names(panels)[grep("^month_",names(panels))]) {
  t <- dimnames(panels[[which_panel]])[[1]]
  u <- match(t,dates)
  runs <- as.integer(table(cumsum(c(TRUE,diff(u)>1))))
  for (k in c(7L,12L)) {
    v <- if (k==7L) "hatch" else "juvenile_modifier"
    selected <- subset(s,panel==which_panel & metric==v & zone=="all" &
                     (is.na(deep_share) | deep_share==p$egg_depth_deep_share))
    stopifnot(nrow(selected)==1L,selected$n==3*sum(pmax(runs-k+1,0)))
  }
}
tab(synthetic,"synthetic")
tab(ledger,"inventory")
tab(offset,"offset")
tab(pair,"contrasts")
tab(s,"dose-summary")
tab(subset(dose,metric=="hatch" & deep_share==p$egg_depth_deep_share),"hatch")
print(subset(pair,pair=="all" & threshold_pp==5,
    select=c(panel,periods,large_pairs,opposed_pairs,periods_opposed)),row.names=FALSE)
print(subset(s,panel=="month_layers" & (is.na(deep_share)|deep_share==p$egg_depth_deep_share),
    select=c(metric,zone,n,original,alternative,mean_diff)),digits=4,row.names=FALSE)
cat("All four oxygen structures, 12 equilibrium checks and matched profile diagnostics passed.\n")
