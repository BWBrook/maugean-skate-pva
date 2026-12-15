#!/usr/bin/env Rscript
# Post-lock empirical sensitivity runs described in v1-review-experiments.md.
# No forecast files, external estimates or changes to the frozen code.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
extra <- "--refine" %in% args
event <- "--event" %in% args
stopifnot(!event || !extra, all(grepl("^--(quick$|event$|refine$|workers=)",args)))
v1_lock_check()
ctx <- v1_context()
full <- v1_input(ctx,full=TRUE)
training <- v1_fold(full,"train")
settings <- v1_settings(ctx,if (quick) 17L else 97L)
settings$k <- c(1,settings$k)
settings$phi_j <- c(10,settings$phi_j)
op <- ctx$bundle$params$egg_hatch_surv_benign
low <- op/ctx$mlt$R0
stopifnot(low>=v1_limits(ctx,"egg_hatch_surv_benign")[1],op>low)
if (quick) settings$calendar <- "central"
scope <- if (event) "event" else if (extra) "refine" else "graded"
root <- file.path("outputs",paste0("v1_review_",scope,if (quick) "_quick" else ""))
dir.create(root,recursive=TRUE,showWarnings=FALSE)
# Each row is an integration task with its conditional prior. For the
# event experiment, e and w have the same prior in all five families.
if (event) {
  ex <- v1_grid(ctx,"HA",small=quick)$excess
  design <- expand.grid(hyp=c("HA","HE","HJ","HQ","HX"),calendar=settings$calendar,
                        window=settings$windows,e=unique(ex),stringsAsFactors=FALSE)
  design$prior <- 1/nrow(design)
} else {
  design <- v1_component_design(settings)
  design$e <- NA_real_
}
us <- if (event) c(0,1) else if (quick) c(0,.5,1) else if (extra) seq(1,31,2)/32 else (0:16)/16
jobs <- design[rep(seq_len(nrow(design)),each=length(us)),]
jobs$u <- rep(us,nrow(design))
jobs$H <- low*(op/low)^jobs$u
jobs$H[jobs$u==1] <- op
jobs$index <- seq_len(nrow(jobs))

# Build every stable schedule before forking. Change only hatch probability
# between backgrounds. The historical forcing is common to all cases.
contexts <- lapply(settings$calendar,function(cal) {
  x <- v1_timing(ctx,cal)
  lapply(us,function(u) {
    b <- x$bundle
    b$params$egg_hatch_surv_benign <- jobs$H[match(u,jobs$u)]
    out <- .build_v1_static_context(b,x$forcing,effort=x$survey_eff)
    stopifnot(abs(out$mlt$R0-ctx$mlt$R0^u)<1e-9)
    out
  })
})
names(contexts) <- settings$calendar

grid_for <- function(h) {
  z <- v1_grid(ctx,h,pulse=FALSE,small=quick,
               slopes=if (quick) c(.01,.025,.05) else v1_slopes(ctx))
  if (event) {
    z$excess <- 0
    z <- unique(z)
  }
  z
}
grids <- setNames(lapply(unique(jobs$hyp),grid_for),unique(jobs$hyp))
jobs$nodes <- vapply(jobs$hyp,function(h) nrow(grids[[h]]),integer(1))

# The standard nuisance grid is a literal subset of the enlarged grid.
# Record structural state likelihoods, keeping the same latent trajectory
# through all years. Distinguish training, full, and the count increment.
summarise_grid <- function(lib,tr,fo,extended) {
  ct <- fo$counts$nodes
  ks <- extended | ct$k!=1
  ph <- extended | fo$size$phi!=10
  avg <- v1_row_logmean
  tr_count <- avg(tr$counts$logmass[,ks,drop=FALSE])
  fo_count <- avg(fo$counts$logmass[,ks,drop=FALSE])
  tr_size <- avg(tr$size$logmass[,ph,drop=FALSE])
  fo_size <- avg(fo$size$logmass[,ph,drop=FALSE])
  tr_joint <- tr_count+tr_size+tr$tag
  fo_joint <- fo_count+fo_size+fo$tag
  stopifnot(all(tr$tag==fo$tag))
  if (extended) stopifnot(max(abs(fo_joint-fo$loglik))<1e-9,max(abs(tr_joint-tr$loglik))<1e-9)
  ll <- v1_logmean(fo_joint)
  w <- v1_softmax(fo_joint)
  minimum <- function(m,i,total) {
    sum(w*exp(avg(m[,i,drop=FALSE])-total))*sum(i)/ncol(m)
  }
  pk <- if (extended) minimum(fo$counts$logmass,ct$k==1,fo_count) else 0
  pj <- if (extended) minimum(fo$size$logmass,fo$size$phi==10,fo_size) else 0
  out <- data.frame(extended=extended,log_train=v1_logmean(tr_joint),
                    log_count=v1_logmean(fo_count+tr_size+fo$tag),
                    log_full=ll,log_survey=v1_logmean(fo_count+fo_size),pk=pk,pj=pj)
  first <- which(!duplicated(lib$state))
  targets <- t(vapply(lib$summaries,v1_demographic_targets,numeric(6),mapping="all"))
  pop <- data.frame(extended=extended,state=seq_along(first),excess=lib$z$excess[first],
                    prob=as.vector(rowsum(w,lib$state,reorder=FALSE)),
                    lambda=targets[,"lambda_endpoint"],survival=targets[,"survival"])
  stopifnot(abs(sum(pop$prob)-1)<1e-10)
  list(tab=out,pop=pop)
}
evidence_by_observation <- function(tr,fo) {
  do.call(rbind,lapply(c("train","full"),function(stage) {
    m <- if (stage=="train") tr else fo
    ct <- m$counts$nodes
    size <- v1_row_logmean(m$size$logmass[,m$size$phi!=10,drop=FALSE])
    do.call(rbind,lapply(c(-1,settings$delta),function(delta) {
      use <- ct$k!=1 & (delta==-1 | ct$delta==delta)
      z <- v1_row_logmean(m$counts$logmass[,use,drop=FALSE])
      data.frame(stage=stage,delta=delta,counts=v1_logmean(z),
                 survey=v1_logmean(z+size),joint=v1_logmean(z+size+m$tag))
    }))
  }))
}
task <- function(i) {
  j <- jobs[i,]
  x <- contexts[[j$calendar]][[match(j$u,us)]]
  z <- grids[[j$hyp]]
  if (event) z$excess <- j$e
  lib <- v1_analysis_library(x,j$hyp,grid=z,window_end=j$window)
  tr <- v1_marginal(x,lib,training,settings)
  fo <- v1_marginal(x,lib,full,settings)
  a <- summarise_grid(lib,tr,fo,FALSE)
  b <- summarise_grid(lib,tr,fo,TRUE)
  block <- if (!event && j$u %in% c(0,1)) evidence_by_observation(tr,fo) else NULL
  list(index=i,tab=rbind(a$tab,b$tab),pop=rbind(a$pop,b$pop),block=block)
}
# Distribute the largest libraries across workers. Each task is deterministic.
ix <- order(-jobs$nodes,jobs$index)
batch <- split(ix,(seq_along(ix)-1L) %/% max(96L,workers*10L))
message(nrow(jobs)," ",scope," tasks, ",sum(jobs$nodes)," structural rows")
all_results <- list()
for (i in seq_along(batch)) {
  z <- v1_map(batch[[i]],task,workers)
  saveRDS(z,file.path(root,sprintf("batch-%02d.rds",i)))
  all_results <- c(all_results,z)
  message("Completed ",i,"/",length(batch))
}
all_results <- all_results[order(vapply(all_results,"[[",integer(1),"index"))]
stopifnot(identical(vapply(all_results,"[[",integer(1),"index"),jobs$index))
collect <- function(name) {
  a <- lapply(all_results,"[[",name)
  idx <- rep(jobs$index,vapply(a,NROW,integer(1)))
  if (!length(idx)) return(NULL)
  data.frame(jobs[idx,],do.call(rbind,a),row.names=NULL)
}
result <- list(jobs=jobs,tab=collect("tab"),pop=collect("pop"),block=collect("block"),
               settings=settings,stamp=v1_code_stamp(training),full_hash=v1_data_hash(full))
stopifnot(nrow(result$tab)==nrow(jobs)*2L)
saveRDS(result,file.path(root,"result.rds"))
v1_lock_check()
