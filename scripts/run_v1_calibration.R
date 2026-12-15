#!/usr/bin/env Rscript
# Validate the final integrated forecast on *fresh* synthetic surveys.
# This uses the full marginal likelihood of the protocol, not the simpler
# conditional reference law used in the cross-model power experiment.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
controls <- "--controls" %in% args
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctx <- v1_context()
settings <- v1_settings(ctx,if (quick) 25L else 97L)
design <- v1_component_design(settings)
root <- if (controls) "outputs/v1_controls" else "outputs/v1_calibration"
if (quick) root <- paste0(root,"_quick")
dir.create(root,showWarnings=FALSE,recursive=TRUE)
n_pred <- if (quick) 512L else 4096L
cases <- c(prior=200L,flat=100L,steep=100L,site_step=100L,scatter=100L)
# Supplemental fixed-truth controls requested after inspecting the first
# three calibration batches. Fixed H0 can be at the upper support limit
# even under exactly the fitted design. Keep the original draws unchanged.
if (controls) cases <- c(H0=100L,HA=100L)
if (quick) cases[] <- 2L
jobs <- data.frame(case=rep(names(cases),cases),rep=sequence(cases))
jobs$seed <- 9200000L+10000L*match(jobs$case,names(cases))+jobs$rep
if (controls) jobs$seed <- jobs$seed+100000L
cases0 <- v1_power_cases(ctx)
cases0$flat <- cases0$H0
cases0$flat$z$replacement <- 1L
cases0$flat$pred <- v1_predict(ctx,cases0$flat$z,cases0$flat$cfg)
cat("Preparing",nrow(design),"components for",nrow(jobs),"independent data sets\n")
# Shared lookups are read-only after the libraries have been projected.
lib <- lapply(seq_len(nrow(design)),function(i) {
  a <- design[i,]
  x <- v1_timing(ctx,a$calendar)
  v1_analysis_library(x,a$hyp,window_end=a$window,small=quick)
})
targets <- lapply(lib,function(l) t(vapply(l$summaries, v1_demographic_targets,
                                           numeric(6), mapping="all")))
stopifnot(all(vapply(targets,function(x) all(is.finite(x)),logical(1))))
pick <- function(x) x[sample.int(length(x),1L)]
generate <- function(job) {
  set.seed(job$seed)
  if (job$case=="prior") {
    idx <- v1_pick(design$prior,1L)
    l <- lib[[idx]]
    i <- sample.int(nrow(l$z),1L)
    p <- v1_row(l,i)
    cfg <- v1_analysis_config(ctx,count_size=pick(settings$k),soak=pick(settings$delta),
                              length_precision=pick(settings$phi_j),site_precision=pick(settings$phi_w))
    truth <- l$hyp
    rate <- pick(settings$rate)
  } else {
    g <- cases0[[job$case]]
    p <- g$pred
    cfg <- g$cfg
    truth <- g$z$hyp
    rate <- g$rate
  }
  list(data=v1_draw(ctx,p,rate,cfg),truth=truth,rate=rate,
       target=v1_demographic_targets(p,"all")[c("lambda_endpoint","survival")])
}

calibrate <- function(j) {
  job <- jobs[j,]
  gen <- generate(job)
  tr <- v1_fold(gen$data,"train")
  fits <- lapply(lib,function(l) v1_marginal(ctx,l,tr,settings))
  prob <- v1_softmax(log(design$prior)+vapply(fits,"[[",numeric(1),"log_ev"))
  # Responses of H0 and HM are identical in the primary observation model.
  model <- ifelse(design$hyp=="HM","H0",design$hyp)
  w <- tapply(prob,model,sum)
  truth <- ifelse(gen$truth=="HM","H0",gen$truth)
  # Exact conditional posterior CDF including ties on discrete support.
  set.seed(job$seed+20000000L)
  rank <- vapply(names(gen$target),function(key) {
    a <- gen$target[[key]]
    u <- runif(1)
    sum(vapply(seq_along(lib),function(i) {
      y <- targets[[i]][lib[[i]]$state,key]
      prob[i]*sum(fits[[i]]$weights*((y<a-1e-10)+u*(abs(y-a)<=1e-10)))
    },numeric(1)))
  },numeric(1))
  # A single component, biological row and nuisance setting for each
  # trajectory. Only now reveal the sample sizes of the held-out surveys.
  count <- tabulate(v1_pick(prob,n_pred),nbins=length(lib))
  test <- v1_fold(gen$data,"test")
  den <- test$survey[c("year","measured","focal")]
  parts <- lapply(which(count>0),function(i) {
    seed <- job$seed*100L+i
    z <- v1_future_nodes(ctx,lib[[i]],fits[[i]],tr,settings,count[i],seed)
    v1_future_sim(z,seed+100000000L,den)
  })
  draws <- lapply(1:3,function(k)
    do.call(rbind,lapply(parts,"[[",k))[,c("count","juvenile","wha"),drop=FALSE])
  ci <- v1_intervals(draws,test)
  cover <- function(metric) mean(ci$covered[ci$measure==metric])
  data.frame(job,truth=truth,rate=gen$rate,top=names(which.max(w)),
             true_mass=unname(w[truth]),max_mass=max(w),
             early_mass=unname(w["HE"]+w["HJ"]),count=cover("count"),
             small=cover("juvenile"),wha=cover("wha"),
             rank_lambda=unname(rank[1]),rank_survival=unname(rank[2]))
}

# Interleave cases and checkpoint each batch with a reproducible seed.
set.seed(837351L)
order_jobs <- sample.int(nrow(jobs))
batch_size <- if (quick) 10L else if (controls) 40L else 60L
batches <- split(order_jobs, (seq_along(order_jobs)-1L)%/%batch_size)
for (i in seq_along(batches)) {
  a <- do.call(rbind,v1_map(batches[[i]],calibrate,workers))
  stopifnot(!anyNA(a),all(a$rank_lambda>=0 & a$rank_lambda<=1+1e-9))
  write.csv(a,file.path(root,sprintf("batch%02d.csv",i)),row.names=FALSE)
  cat(sprintf("Finished forecast batch %d/%d\n",i,length(batches)))
  flush.console()
}
a <- do.call(rbind,lapply(seq_along(batches),function(i)
  read.csv(file.path(root,sprintf("batch%02d.csv",i)))))
stopifnot(nrow(a)==nrow(jobs),setequal(a$seed,jobs$seed),!anyDuplicated(a$seed))
z <- v1_group(a,"case",function(d) {
  central <- function(u) u>=.05 & u<=.95
  values <- list(count=d$count,small=d$small,wha=d$wha,lambda=central(d$rank_lambda),
                 survival=central(d$rank_survival),lambda_rank=d$rank_lambda,
                 survival_rank=d$rank_survival,correct=d$top==d$truth,correct_mass=d$true_mass,
                 top_mass=d$max_mass,early_mass=d$early_mass,early_top=d$top %in% c("HE","HJ"))
  data.frame(metric=names(values),estimate=vapply(values,mean,numeric(1)),
             mcse=vapply(values,sd,numeric(1))/sqrt(nrow(d)),n=nrow(d),row.names=NULL)
})
write.csv(z,file.path(root,"calibration.csv"),row.names=FALSE)
print(xtabs(estimate~case+metric,z),digits=3)
