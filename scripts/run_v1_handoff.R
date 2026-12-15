#!/usr/bin/env Rscript
# One year of the historical process on the public OpenPVA release.
# No observation likelihood, external targets, intervention or forecast.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
stopifnot(all(grepl("^--(workers=|quick$)",args)))
v1_lock_check()
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctx <- v1_context()
cases <- v1_handoff_cases(ctx)
take <- if (quick) c(8L,10L) else 1:12
nr <- if (quick) 2L else 256L
n <- if (quick) 500L else ctx$bundle$params$n0_2014_free_swimming
root <- if (quick) "outputs/v1_handoff_quick" else "outputs/v1_handoff"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
prepare <- function(i) {
  h <- v1_handoff_history(ctx,cases[i,])
  d <- cases$start[i]
  cfg <- v1_handoff_setup(h,d)
  stopifnot(length(cfg$path)==12L,all(vapply(cfg$path,function(a)
    all(is.finite(unlist(a)) & unlist(a)>=0 & unlist(a)<=1+1e-12),logical(1))))
  # The annual dose must be exactly the compounded event probability
  # after factoring out the common historical gillnet exposure.
  m <- cfg$init$index+1:12
  g <- (1-ctx$forcing$gillnet_mort_annual[m])^(1/12)
  adult <- vapply(cfg$path,"[[",numeric(1),"adult_mult")
  stopifnot(abs(prod(adult/g)-(1-cases$excess[i]))<1e-12)
  if (cases$hyp[i]=="HM")
    stopifnot(max(abs(cfg$path[[1]]$transition-cfg$path[[8]]$transition))>1e-7)
  list(setup=cfg,truth=v1_handoff_reference(h,d,n))
}
prepared <- v1_map(take,prepare,min(length(take),workers))
design <- cases[take,]
n_cases <- nrow(design)
job <- expand.grid(index=seq_len(n_cases),rep=seq_len(nr))
job$seed <- 51000000L+1000L*take[job$index]+job$rep
if (quick) job$seed <- job$seed+3000000L
stopifnot(!anyDuplicated(c(job$seed,job$seed+1000000L)))
one <- function(i) {
  p <- prepared[[job$index[i]]]
  a <- v1_handoff_run(p$setup,n,job$seed[i])
  v <- v1_handoff_extract(a)
  stopifnot(identical(names(v),names(p$truth)))
  v
}
message(nrow(job)," runs with ",n," free swimmers at the boundary")
# A stride of 12 under a prescheduled parallel map could assign a worker
# a single biological case. Every replicate still has two distinct seeds.
runs <- do.call(rbind,v1_map(seq_len(nrow(job)),one,workers))
stopifnot(!anyNA(runs),nrow(runs)==nrow(job),ncol(runs)==21L)
replay <- seq_len(n_cases)
serial <- do.call(rbind,lapply(replay,one))
stopifnot(identical(serial,runs[replay,,drop=FALSE]))
dat <- data.frame(case=design$case[job$index],rep=job$rep,seed=job$seed,runs)
write.csv(dat,file.path(root,"replicates.csv"),row.names=FALSE)
write.csv(design,file.path(root,"design.csv"),row.names=FALSE)
if (quick) {
  message("Quick inventory and serial identity checks passed. No inference from two replicates.")
  quit(save="no")
}
summary <- do.call(rbind,lapply(seq_along(prepared),function(i) {
  exact <- prepared[[i]]$truth
  z <- runs[job$index==i,,drop=FALSE]
  av <- colMeans(z)
  se <- apply(z,2,sd)/sqrt(nr)
  bias <- av-exact
  data.frame(case=design$case[i],target=names(exact),n=n,reps=nr,expected=unname(exact),
             average=av,mcse=se,error=bias,relative=bias/exact,
             z=ifelse(se>0,bias/se,ifelse(bias==0,0,sign(bias)*Inf)),row.names=NULL)
}))
write.csv(summary,file.path(root,"summary.csv"),row.names=FALSE)
print(head(summary[order(-abs(summary$z)),],6),digits=4,row.names=FALSE)
message("Inventory and boundary checks passed. Serial replays ",n_cases,
        ". Flags above 4.5 MCSE ",sum(abs(summary$z)>4.5))
stopifnot(all(is.finite(summary$z)),all(abs(summary$z)<=4.5))
