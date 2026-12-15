#!/usr/bin/env Rscript
# Explicit, ordered stages for the conditional hindcast. Use --synthetic
# --quick to exercise the entire path without reading any monitoring catches.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
stage <- sub("^--stage=","",grep("^--stage=",args,value=TRUE))
synthetic <- "--synthetic" %in% args
small <- "--quick" %in% args
stopifnot(length(stage)==1L, stage %in% c("forecast","score","gof","stress","freeze","all"),
          synthetic || (!small && stage!="all"),
          all(grepl("^--(stage=|workers=|synthetic$|quick$)",args)))
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctx <- v1_context()
settings <- v1_settings(ctx,if (small) 25L else 97L)
n <- if (small) 1024L else 65536L
if (small) {
  settings$calendar <- "central"
  settings$windows <- c(4L,12L)
}
root <- paste0("outputs/v1_hindcast",if (synthetic) "_synthetic" else "",if (small) "_quick" else "")
dir.create(root,recursive=TRUE,showWarnings=FALSE)
if (synthetic) {
  sim <- v1_rep(ctx,v1_power_cases(ctx)$HA,7450104L)
  tr <- v1_fold(sim,"train")
} else {
  v1_lock_check()
  tr <- v1_input(ctx,full=FALSE)
}
stamp <- v1_code_stamp(tr)
run_stage <- function(step) stage=="all" || stage==step
save_table <- function(x,step,name) {
  path <- file.path(root,step)
  dir.create(path,showWarnings=FALSE,recursive=TRUE)
  write.csv(x,file.path(path,paste0(name,".csv")),row.names=FALSE)
}
save_bulk <- function(x,stem) {
  dest <- file.path(root,paste0(stem,".rds"))
  tmp <- tempfile(tmpdir=root)
  on.exit(unlink(tmp))
  saveRDS(x,tmp,compress=FALSE)
  stopifnot(file.rename(tmp,dest))
}
load_step <- function(step) {
  o <- readRDS(file.path(root,paste0(step,".rds")))
  if (!identical(o$stamp,stamp) || !identical(o$settings,settings))
    stop("Code, engine, training inputs or settings differ from saved stage ",step)
  o
}
report <- function(obj,step) {
  save_table(obj$run$design,step,"components")
  save_table(v1_parameter_table(obj$run),step,"marginals")
  save_table(v1_aggregate_evidence(obj$run),step,"evidence")
  save_table(obj$run$seasonal,step,"seasonal-diagnostic")
  save_table(do.call(rbind,lapply(obj$baselines,function(b) data.frame(model=b$hyp,b$grid))),
             step,"baseline-filters")
}
if (run_stage("forecast")) {
  message("Training on the three survey years and the dated event record")
  fit <- v1_run_components(ctx,tr,settings,workers,small,n=n%/%2L)
  fc <- v1_forecasts(fit,n=n)
  bases <- v1_benchmarks(ctx,tr$survey,settings,n=n)
  obj <- list(stamp=stamp,settings=settings,run=fit,forecasts=fc,baselines=bases)
  pred <- rbind(v1_forecast_table(fc),v1_benchmark_table(bases))
  ev <- v1_event_precision(ctx,tr,fit,bases,n)
  stopifnot(!anyNA(pred),!anyNA(ev))
  save_bulk(obj,"forecast")
  save_table(stamp,"forecast","input-sha256")
  save_table(pred,"forecast","predictions")
  save_table(ev,"forecast","rebound")
  report(obj,"forecast")
  message("Forecast sealed with ",sum(fit$design$structural_nodes)," structural rows across ",
          nrow(fit$design)," components. No held-out sample sizes used.")
}
if (stage!="forecast") {
  tfit <- load_step("forecast")
  d <- if (synthetic) sim else v1_input(ctx,full=TRUE)
  stopifnot(identical(tr$survey,d$survey[.V1_TRAIN,]),identical(tr$tel,d$tel))
  test <- v1_fold(d,"test")
  full_hash <- v1_data_hash(d)
}
if (run_stage("score")) {
  message("Evaluating sealed predictions, then computing integrated evidence increments")
  assessed <- rbind(v1_forecast_table(tfit$forecasts,test),v1_benchmark_table(tfit$baselines,test))
  stored <- read.csv(file.path(root,"forecast","predictions.csv"))
  a <- subset(assessed,metric=="count")
  b <- subset(stored,metric=="count")
  stopifnot(identical(a$model,b$model),identical(a$year,b$year),
            all(a[,4:10]==b[,4:10]))
  fit <- v1_run_components(ctx,d,settings,workers,small)
  obj <- list(stamp=stamp,settings=settings,full_hash=full_hash,run=fit,
              baselines=v1_benchmarks(ctx,d$survey,settings))
  scores <- v1_scores(tfit,obj)
  branches <- v1_branch_scores(tfit$run,fit)
  for (k in c("primary","survey_only")) {
    y <- subset(branches,branch==k)
    u <- scores[scores$input==if (k=="primary") "survey_and_tags" else "survey",]
    stopifnot(max(abs(y$score-u$joint[match(y$hyp,u$model)])) < 1e-8)
  }
  save_bulk(obj,"score")
  save_table(assessed,"score","assessment")
  save_table(scores,"score","scores")
  save_table(branches,"score","branch-scores")
  save_table(v1_bind(fit$design,fit$pieces,"length_cdf"),"score","modal-length-cdf")
  modes <- do.call(rbind,lapply(fit$pieces,"[[","modal"))
  save_table(cbind(fit$design[c("component","window","calendar")],modes),"score","modal-settings")
  save_table(data.frame(input="full_object",sha256=full_hash),"score","input-sha256")
  report(obj,"score")
  print(scores,digits=4,row.names=FALSE)
}
if (stage %in% c("gof","stress","freeze","all")) {
  ffit <- load_step("score")
  stopifnot(identical(ffit$full_hash,full_hash))
}
if (run_stage("gof")) {
  x <- v1_run_gof(ctx,d,workers,small)
  save_table(x$summary,"gof","tests")
  save_table(x$modes,"gof","profile-settings")
  save_bulk(list(stamp=stamp,settings=settings,full_hash=full_hash,result=x),"gof")
  print(subset(x$summary,case=="reference",select=c(hyp,stat,B,p,mcse,lower,upper)),digits=4,row.names=FALSE)
}
if (run_stage("stress")) {
  if (synthetic) {
    s <- d$survey
    appendix <- data.frame(year=s$year,ge600=s$measured-s$juvenile,lt600=s$juvenile,role="sensitivity")
  } else appendix <- read.csv("data/historical-appendix1.csv")
  a <- v1_run_stresses(ctx,d,settings,appendix,workers,small)
  ref <- subset(ffit$run$design,calendar=="central" & window==4L)
  u <- subset(a,case=="reference")
  stopifnot(max(abs(u$log_full-ref$log_ev[match(u$hyp,ref$hyp)])) < 1e-9)
  save_table(a,"stress","structural")
  save_bulk(list(stamp=stamp,settings=settings,full_hash=full_hash,result=a),"stress")
  message("Checked ",length(unique(a$case))," structural settings")
}
if (run_stage("freeze")) {
  # No deletion, retuning or reweighting after GOF. Label the conditional
  # predictions of every model, including any rejected reference cases.
  gof <- load_step("gof")
  stress <- load_step("stress")
  stopifnot(identical(gof$full_hash,full_hash),identical(stress$full_hash,full_hash))
  atoms <- v1_atoms(ffit$run)
  qs <- v1_freeze_summaries(ctx,atoms)
  alt <- v1_freeze_summaries(ctx,atoms,split=TRUE)
  draws <- v1_freeze_draws(ctx,atoms,n=n%/%2L)
  stopifnot(nrow(qs)==288L,all(qs$p05<=qs$p25 & qs$p25<=qs$p50 &
                               qs$p50<=qs$p75 & qs$p75<=qs$p95),
            identical(qs[!qs$target %in% .v1_targets[1:3],],alt[!alt$target %in% .v1_targets[1:3],]))
  save_bulk(draws,"paired-draws")
  save_table(data.frame(file="paired-draws.rds",
                        sha256=unname(tools::sha256sum(file.path(root,"paired-draws.rds"))),
                        draws=n%/%2L,seed=732400L),"freeze","draw-archive")
  save_table(atoms,"freeze","state-probabilities")
  save_table(qs,"freeze","predictions")
  save_table(subset(alt,target %in% .v1_targets[1:3]),"freeze","asymmetric-anchor")
  primary <- subset(gof$result$summary,case=="reference",select=c(hyp,p,reject,near_cutoff))
  save_table(primary,"freeze","reference-check")
  message("Archived paired scale draws, exact finite support and ",nrow(qs)," conditional summaries")
}
if (!synthetic) v1_lock_check()
