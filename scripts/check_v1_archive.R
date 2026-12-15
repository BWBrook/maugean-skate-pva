#!/usr/bin/env Rscript
# Validate compact public results independently of the bulk RDS files.
# --export verifies and copies a completed local stage to the evidence tree.
# No fitting or external observations. The forecast checks use the prefix only.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(all(args %in% c("--forecast","--export")))
only <- "--forecast" %in% args
export <- "--export" %in% args
root <- "outputs/v1_hindcast"
folders <- c(forecast="v1-forecast",score="v1-hindcast",gof="v1-hindcast/gof",
             stress="v1-hindcast/stress",freeze="ckmr-freeze")
paths <- function(step,filename) {
  where <- if (export) file.path(root,step) else file.path("docs/evidence",folders[[step]])
  file.path(where,paste0(filename,".csv"))
}
expected <- list(
  forecast=c("components","evidence","marginals","baseline-filters","input-sha256","rebound",
             "seasonal-diagnostic","predictions"),
  score=c("components","evidence","marginals","baseline-filters","input-sha256","assessment",
          "seasonal-diagnostic","branch-scores","scores","modal-settings","modal-length-cdf"),
  gof=c("tests","profile-settings"),
  stress="structural",
  freeze=c("reference-check","state-probabilities","predictions","asymmetric-anchor","draw-archive"))
steps <- if (only) "forecast" else names(expected)
get_csv <- function(step,name) read.csv(paths(step,name),stringsAsFactors=FALSE)
approx_equal <- function(x,y,tol=1e-9) {
  ok <- all.equal(x,y,tolerance=tol,check.attributes=FALSE)
  if (!isTRUE(ok)) stop(paste(ok,collapse=" "))
}
quantiles <- function(x) {
  b <- as.matrix(x[intersect(c("p025","p05","p25","p50","p75","p95","p975"),names(x))])
  stopifnot(all(is.finite(b)),all(apply(b,1,function(q) all(diff(q)>=0))))
}
check_sum <- function(w,group) stopifnot(max(abs(tapply(w,group,sum)-1))<1e-8)
v1_lock_check()
ctx <- v1_context()
tr <- v1_input(ctx)
for (step in steps) stopifnot(all(file.exists(paths(step,expected[[step]]))))
stamp <- get_csv("forecast","input-sha256")
self <- v1_code_stamp(tr)
# Source files must match. The binary serialisation of the training data
# and engine may vary across R versions, so name either discrepancy.
approx_equal(stamp,self)
for (step in intersect(steps,c("forecast","score"))) {
  design <- get_csv(step,"components")
  stopifnot(nrow(design)==33L,sum(design$structural_nodes)==616410L,
            abs(sum(design$prior)-1)<1e-10,abs(sum(design$post)-1)<1e-10)
  approx_equal(design$post,v1_softmax(log(design$prior)+design$log_ev))
  check_sum(design$within,design$hyp)
  ev <- get_csv(step,"evidence")
  stopifnot(all(table(ev$branch)==7L),!anyDuplicated(ev[c("branch","hyp")]))
  check_sum(ev$post,ev$branch)
  primary <- subset(ev,branch=="primary")
  for (h in primary$hyp) {
    x <- subset(design,hyp==h)
    approx_equal(v1_weighted_logmean(x$log_ev,x$prior),primary$log_ev[primary$hyp==h])
    approx_equal(sum(x$post),primary$post[primary$hyp==h])
  }
  stopifnot(diff(range(primary$log_ev[primary$hyp %in% c("H0","HM")]))<1e-9)
  pars <- get_csv(step,"marginals")
  check_sum(pars$posterior,interaction(pars$parameter,pars$hyp,drop=TRUE))
  check_sum(pars$prior,interaction(pars$parameter,pars$hyp,drop=TRUE))
  b <- get_csv(step,"baseline-filters")
  check_sum(b$weight,b$model)
}
pred <- get_csv("forecast","predictions")
quantiles(pred)
stopifnot(nrow(pred)==102L,!anyDuplicated(pred[c("model","year","metric")]),
          !any(c("observed","covered","measured","focal") %in% names(pred)),
          setequal(pred$year,2023:2025),all(pred$p025>=0),
          all(pred$p975[pred$metric %in% c("juvenile","wha")]<=1))
cat("Forecast inputs, posterior masses, component totals and 102 predictive intervals verified\n")
if (!only) {
  full <- v1_input(ctx,TRUE)
  stopifnot(identical(v1_data_hash(full),get_csv("score","input-sha256")$sha256))
  test <- v1_fold(full,"test")$survey
  assessment <- get_csv("score","assessment")
  quantiles(assessment)
  stopifnot(nrow(assessment)==78L,all(assessment$covered==
              (assessment$observed>=assessment$p025 & assessment$observed<=assessment$p975)))
  for (metric in unique(assessment$metric)) {
    y <- assessment[assessment$metric==metric,]
    stopifnot(all(y$observed==test[[metric]][match(y$year,test$year)]))
  }
  approx_equal(subset(assessment,metric=="count")[names(pred)],subset(pred,metric=="count"))
  scores <- get_csv("score","scores")
  branches <- get_csv("score","branch-scores")
  for (key in c("primary","survey_only")) {
    u <- subset(branches,branch==key)
    x <- subset(scores,input==if (key=="primary") "survey_and_tags" else "survey")
    approx_equal(u$score,u$log_ev_full-u$log_ev_train)
    approx_equal(u$score,x$joint[match(u$hyp,x$model)])
    approx_equal(x$joint,x$counts+x$size_given_counts)
  }
  for (h in c("constant","walk")) {
    ll <- function(step) v1_logmean(subset(get_csv(step,"baseline-filters"),model==h)$log_ev)
    approx_equal(ll("score")-ll("forecast"),scores$counts[scores$model==h])
  }
  gof <- get_csv("gof","tests")
  stopifnot(nrow(gof)==32L,all(gof$B==ifelse(gof$case=="reference",4999L,1999L)),
            all(abs(gof$p-(1+gof$exceedances)/(1+gof$B))<1e-12),all(gof$reject==(gof$p<.05)))
  ref <- subset(gof,case=="reference",select=c(hyp,p,reject,near_cutoff))
  approx_equal(ref,get_csv("freeze","reference-check"))
  stress <- get_csv("stress","structural")
  stopifnot(nrow(stress)==154L,!anyDuplicated(stress[c("hyp","case")]))
  check_sum(stress$post,stress$case)
  atoms <- get_csv("freeze","state-probabilities")
  stopifnot(nrow(atoms)==2160L,!anyDuplicated(atoms[c("mapping","component","state")]))
  for (w in c("prior","survey","posterior")) check_sum(atoms[[w]],atoms$mapping)
  all_n <- subset(atoms,mapping=="all")
  gear <- subset(atoms,mapping=="gear")
  invariant <- setdiff(names(atoms),c("mapping",.v1_targets[1:3]))
  approx_equal(all_n[invariant],gear[invariant])
  # The same scaling ratio must hold for all three abundance estimands.
  ratio <- gear[.v1_targets[1:3]]/all_n[.v1_targets[1:3]]
  stopifnot(all(ratio>=1),max(abs(ratio[[1]]-ratio[[2]]))<1e-8,
            max(abs(ratio[[1]]-ratio[[3]]))<1e-8)
  for (w in c("prior","survey","posterior")) {
    by_hyp <- tapply(all_n[[w]],all_n$hyp,sum)
    e <- subset(ev,branch==if (w=="survey") "survey_only" else "primary")
    wt <- if (w=="prior") e$model_prior else e$post
    approx_equal(as.vector(by_hyp),wt[match(names(by_hyp),e$hyp)])
  }
  frozen <- get_csv("freeze","predictions")
  quantiles(frozen)
  approx_equal(frozen,v1_freeze_summaries(ctx,atoms),1e-8)
  training <- read.csv("docs/evidence/v1-forecast/training-targets.csv")
  stopifnot(nrow(training)==nrow(frozen))
  approx_equal(subset(training,conditioning=="prior"),subset(frozen,conditioning=="prior"))
  alt <- subset(v1_freeze_summaries(ctx,atoms,split=TRUE),target %in% .v1_targets[1:3])
  # The abundance-only CSV has a wholly missing trend column, for which
  # read.csv infers logical. Restore its numeric type after checking all NAs.
  saved_alt <- get_csv("freeze","asymmetric-anchor")
  stopifnot(all(is.na(saved_alt$pr_decline)))
  saved_alt$pr_decline <- as.numeric(saved_alt$pr_decline)
  approx_equal(alt,saved_alt,1e-8)
  # Full-scale checks do not require the paired draw archive. When it is
  # present its byte-level digest must also match the reported value.
  archive <- get_csv("freeze","draw-archive")
  rds <- file.path(root,archive$file)
  if (file.exists(rds)) stopifnot(identical(unname(tools::sha256sum(rds)),archive$sha256))
  cat("Held counts, log scores, refit tests, 154 stress rows and 288 external summaries verified\n")
}
if (export) for (step in steps) {
  src <- paths(step,expected[[step]])
  dest <- file.path("docs/evidence",folders[[step]])
  dir.create(dest,showWarnings=FALSE,recursive=TRUE)
  to <- file.path(dest,basename(src))
  if (any(file.exists(to))) {
    old <- file.exists(to)
    if (any(unname(tools::sha256sum(src[old]))!=unname(tools::sha256sum(to[old]))))
      stop("Existing evidence differs. Do not overwrite a frozen result.")
  }
  if (any(!file.exists(to))) stopifnot(all(file.copy(src[!file.exists(to)],dest)))
}
