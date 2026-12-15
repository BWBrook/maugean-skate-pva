#!/usr/bin/env Rscript
# Independent fixed-size prior calibration. No observed survey responses,
# demographic weights or external data. The replay reads four synthetic
# records only. Build the optional count routine in R's temporary directory.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly=TRUE)
quick <- "--quick" %in% args
replay <- "--replay" %in% args
workers <- v1_workers(args)
stopifnot(!quick || !replay,all(grepl("^--(workers=|quick$|replay$)",args)))
RNGkind("Mersenne-Twister","Inversion","Rejection")
root <- file.path("outputs",if (quick) "rank_quick" else if (replay) "rank_replay" else "rank_replication")
dir.create(root,recursive=TRUE,showWarnings=FALSE)
compile <- function() {
  here <- getwd()
  on.exit(setwd(here))
  file <- "v1_rank_counts.c"
  stopifnot(file.copy(file.path("scripts",file),tempdir(),overwrite=TRUE))
  setwd(tempdir())
  stopifnot(system2(file.path(R.home("bin"),"R"),c("CMD","SHLIB",file))==0L)
  dyn.load(paste0("v1_rank_counts",.Platform$dynlib.ext))
}
dll <- compile()
counts <- getNativeSymbolInfo("count_pair",dll)
ctx <- v1_context()
settings <- v1_settings(ctx,if (quick) 17L else 97L)
if (quick) settings$calendar <- "central"
design <- v1_component_design(settings)
cfg <- v1_analysis_config(ctx)
effort <- vapply(settings$delta,function(d) v1_exposure(ctx,d),numeric(6L))
exposure <- function(p) t(p/p[,1])
# A direct check with arbitrary rows and catches, including a zero, a
# large observed total and a very small offset.
set.seed(3731111)
xx <- matrix(exp(runif(31*6,-4,4)),31,6)
yy <- cbind(c(0,15,37,6,78,505),c(0,0,0,0,0,0),c(3550,21,185,2029,4357,1220))
check <- .Call(counts,exposure(xx),effort,settings$rate,settings$k,yy)
direct <- numeric()
for (i in 1:ncol(yy)) for (k in 1:2) {
  j <- seq_len(k*3)
  s <- data.frame(year=.V1_YEARS[j],count=yy[j,i])
  m <- v1_count_mass(ctx,list(pred=list(vulnerable=xx)),s,settings)$total
  direct <- c(direct,max(abs(m-check[,i,k])))
}
stopifnot(max(direct)<1e-8)
message("Largest count log-mass error on test vectors ",signif(max(direct),4))

# Target states are stored once per calendar, window and biological row.
contexts <- setNames(lapply(settings$calendar,function(cal) v1_timing(ctx,cal)),settings$calendar)
lib <- lapply(seq_len(nrow(design)),function(i) {
  a <- design[i,]
  v1_analysis_library(contexts[[a$calendar]],a$hyp,window_end=a$window,small=quick)
})
targets <- lapply(lib,function(l) t(vapply(l$summaries,v1_demographic_targets,
                                            numeric(6),mapping="all")))
all_y <- do.call(rbind,targets)[,c("lambda_endpoint","survival")]
stopifnot(all(is.finite(all_y)))
if (!quick) stopifnot(nrow(all_y)==1080L,sum(vapply(lib,function(a) nrow(a$z),integer(1)))==616410L)

# A separate daily generator. Test each tag for failure before a possible
# exit at the end of that day. Stops at death, exit or the recording limit.
daily <- function(s,exit_probability) {
  days <- seq(as.Date("2018-11-01"),as.Date("2019-10-27"),by="day")
  m <- match(format(days,"%Y-%m"),unique(format(days,"%Y-%m")))
  ns <- length(.v1_tag_dates)
  hazard <- 1-s[m]^(1/.v1_days[m])
  left <- 1-(1-exit_probability)^(1/348)
  at_risk <- fail <- integer(12L)
  active <- rep(TRUE,ns)
  for (i in seq_along(days)) {
    id <- which(active & days[i]>.v1_tag_dates)
    if (!length(id)) next
    dead <- runif(length(id))<hazard[i]
    stopped <- dead | runif(length(id))<left
    active[id[stopped]] <- FALSE
    at_risk[m[i]] <- at_risk[m[i]]+sum(!dead)
    fail[m[i]] <- fail[m[i]]+sum(dead)
  }
  list(alive_days=at_risk,failures=fail)
}
pick <- function(x) x[sample.int(length(x),1L)]
draw <- function(seed) {
  set.seed(seed)
  j <- if (replay) v1_pick(design$prior,1L) else sample.int(nrow(design),1,prob=design$prior)
  l <- lib[[j]]
  i <- sample.int(nrow(l$z),1L)
  if (replay) {
    p <- v1_row(l,i)
    c0 <- v1_analysis_config(ctx,count_size=pick(settings$k),soak=pick(settings$delta),
                              length_precision=pick(settings$phi_j),site_precision=pick(settings$phi_w))
    a <- v1_draw(ctx,p,pick(settings$rate),c0)
  } else {
    # Scalar projection and an independent observation sampler. Site marks
    # and Chao uncertainty do not enter these two marginal likelihoods.
    d <- design[j,]
    p <- v1_predict(contexts[[d$calendar]],l$z[i,],cfg,d$window)
    stopifnot(max(abs(p$vulnerable/l$pred$vulnerable[i,]-1),
                  abs(p$juvenile-l$pred$juvenile[i,]))<1e-10)
    k <- pick(settings$k)
    phi <- pick(settings$phi_j)
    s <- ctx$survey_eff
    scale <- pick(settings$rate)
    power <- pick(settings$delta)
    offset <- s$cpue_deployments*s$mean_soak_hours[1]*(s$mean_soak_hours/s$mean_soak_hours[1])^power
    mu <- scale*offset*p$vulnerable/p$vulnerable[1]
    n <- rpois(6,mu*rgamma(6,shape=k,rate=k))
    extra <- rpois(6,(s$all_deployments_app1-s$cpue_deployments)*s$mean_soak_hours*cfg$extra_rate)
    m <- rbinom(6,n+extra,cfg$recorded)
    pr <- p$juvenile
    if (is.finite(phi)) pr <- rbeta(6,pr*phi,(1-pr)*phi)
    a <- list(survey=data.frame(year=.V1_YEARS,count=n,measured=m,juvenile=rbinom(6,m,pr)),
              tel=daily(p$tel,cfg$drop))
  }
  truth <- v1_demographic_targets(p,"all")[colnames(all_y)]
  stopifnot(max(abs(truth-targets[[j]][l$state[i],colnames(all_y)]))<1e-10)
  list(seed=seed,hyp=l$hyp,truth=truth,s=a$survey,tel=a$tel)
}

# Reuse the first three length factors for both stages. Integrate only
# after accumulating the likelihood over years at fixed precision.
size_pair <- function(l,o) {
  part <- function(j) vapply(settings$phi_j,function(phi)
    v1_mark_ll(l$pred$juvenile[,j,drop=FALSE],o$juvenile[j],o$measured[j],phi),numeric(nrow(l$z)))
  early <- part(1:3)
  late <- part(4:6)
  cbind(v1_row_logmean(early),v1_row_logmean(early+late))
}
ranks <- function(g,log_mass) {
  set.seed(g$seed+if (replay) 20000000L else 7000000L)
  tie <- matrix(runif(4),nrow=2)
  do.call(rbind,lapply(1:2,function(k) {
    w <- v1_softmax(log_mass[,k])
    do.call(rbind,lapply(1:2,function(j) {
      truth <- unname(g$truth[j])
      z <- all_y[,j]
      lo <- sum(w[z<truth-1e-10])
      mass <- sum(w[abs(z-truth)<=1e-10])
      q <- v1_quantile(z,w,c(.05,.95))
      data.frame(seed=g$seed,hyp=g$hyp,stage=c("train","full")[k],
                 target=colnames(all_y)[j],truth=truth,below=lo,equal=mass,
                 u=tie[j,k],rank=lo+tie[j,k]*mass,
                 covered=(q[1]<=truth+1e-10 && truth<=q[2]+1e-10))
    }))
  }))
}
run <- function(seed) {
  samples <- lapply(seed,draw)
  y <- vapply(samples,function(g) g$s$count,numeric(6))
  storage.mode(y) <- "double"
  mass <- array(NA_real_,c(nrow(all_y),2L,length(seed)))
  end <- 0L
  for (j in seq_along(lib)) {
    l <- lib[[j]]
    counts_pair <- .Call(counts,exposure(l$pred$vulnerable),effort,settings$rate,settings$k,y)
    n <- nrow(l$z)
    rows <- end+seq_along(l$summaries)
    for (i in seq_along(samples)) {
      gen <- samples[[i]]
      obs <- gen$s
      size <- size_pair(l,obs)
      ll <- counts_pair[,i,]+size+v1_tag_mass(l,gen$tel)
      if ((quick || replay) && i==1L) {
        for (k in 1:2) {
          ss <- obs[seq_len(3*k),]
          original_count <- v1_count_mass(ctx,l,ss,settings)$total
          original_size <- v1_size_mass(l,ss,settings)$total
          stopifnot(max(abs(original_count-counts_pair[,i,k]),abs(original_size-size[,k]))<1e-8)
        }
      }
      centre <- apply(ll,2,max)
      grouped <- rowsum(exp(sweep(ll,2,centre,"-")),l$state,reorder=FALSE)
      mass[rows,,i] <- sweep(log(grouped),2,centre,"+")+log(design$prior[j]/n)
    }
    end <- max(rows)
  }
  stopifnot(end==nrow(all_y),!anyNA(mass))
  do.call(rbind,lapply(seq_along(samples),function(i) ranks(samples[[i]],mass[,,i])))
}

message("Finished structural and direct count checks")
if (replay) {
  old <- subset(read.csv("docs/evidence/v1-audit/calibration-replicates.csv"),case=="prior")
  pick_ids <- c(1L,74L,133L,200L)
  z <- run(old$seed[pick_ids])
  for (j in 1:2) {
    u <- z[z$stage=="train" & z$target==colnames(all_y)[j],]
    target <- old[[c("rank_lambda","rank_survival")[j]]][match(u$seed,old$seed)]
    gap <- max(abs(target-u$rank))
    cat("Historical synthetic replay",colnames(all_y)[j],"max error",gap,"\n")
    stopifnot(gap<1e-8)
  }
} else {
  seeds <- if (quick) 32000000L+1:3 else 31000000L+1:1000
  chunks <- split(seeds,(seq_along(seeds)-1L)%/%20L)
  waves <- split(seq_along(chunks),(seq_along(chunks)-1L)%/%workers)
  for (i in seq_along(waves)) {
    ix <- waves[[i]]
    z <- v1_map(chunks[ix],run,workers)
    stopifnot(all(vapply(z,is.data.frame,logical(1))))
    for (k in seq_along(ix))
      write.csv(z[[k]],file.path(root,sprintf("part-%02d.csv",ix[k])),row.names=FALSE)
    message("Finished wave ",i,"/",length(waves))
  }
  z <- do.call(rbind,lapply(seq_along(chunks),function(i)
    read.csv(file.path(root,sprintf("part-%02d.csv",i)))))
}
stopifnot(!anyNA(z),all(z$rank>=0 & z$rank<=1+1e-9),!anyDuplicated(z[c("seed","stage","target")]))
write.csv(z,file.path(root,"ranks.csv"),row.names=FALSE)
