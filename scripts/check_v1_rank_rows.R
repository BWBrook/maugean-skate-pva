#!/usr/bin/env Rscript
# Post hoc replay of extreme ranks and changes in the 1,000-history study.
# Keep the seeds and observations fixed. No C extension or new histories.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
RNGkind("Mersenne-Twister","Inversion","Rejection")
x <- v1_context()
a <- v1_settings(x)
cfg <- v1_analysis_config(x)
d <- v1_component_design(a)
z <- read.csv("docs/evidence/v1-audit/rank-replication.csv")
t <- subset(z,stage=="train" & target=="lambda_endpoint")
f <- subset(z,stage=="full" & target=="lambda_endpoint")
stopifnot(nrow(t)==1000L,all(t$seed==f$seed))
indices <- unique(unlist(lapply(list(t$rank,f$rank,f$rank-t$rank),function(x)
  c(which.min(x),which.max(x)))))
seeds <- t$seed[indices]
print(seeds)
cal <- setNames(lapply(a$calendar,function(s) v1_timing(x,s)),a$calendar)
lib <- lapply(seq_len(nrow(d)),function(i)
  v1_analysis_library(cal[[d$calendar[i]]],d$hyp[i],window_end=d$window[i]))
stopifnot(sum(vapply(lib,function(l) nrow(l$z),integer(1)))==616410L)
# Replay observations using the stored vectorised predictions and the
# production exposure function. Use individual at-risk durations to
# reconstruct the right-censored monthly event history.
sample_value <- function(v) v[sample.int(length(v),1)]
reconstruct <- function(seed) {
  set.seed(seed)
  k <- sample.int(nrow(d),1,prob=d$prior)
  l <- lib[[k]]
  i <- sample.int(nrow(l$z),1)
  pred <- v1_row(l,i)
  size <- sample_value(a$k)
  phi <- sample_value(a$phi_j)
  scale <- sample_value(a$rate)
  delta <- sample_value(a$delta)
  expected <- scale*v1_exposure(x,delta)*pred$vulnerable/pred$vulnerable[1]
  counts <- rpois(6,expected*rgamma(6,shape=size,rate=size))
  raw <- counts+with(x$survey_eff,
    rpois(6,(all_deployments_app1-cpue_deployments)*mean_soak_hours*cfg$extra_rate))
  m <- rbinom(6,raw,cfg$recorded)
  p <- pred$juvenile
  if (is.finite(phi)) p <- rbeta(6,p*phi,(1-p)*phi)
  s <- data.frame(year=.V1_YEARS,count=counts,raw=raw,measured=m,
                  juvenile=rbinom(6,m,p),focal=0,wha=0)
  fail <- -expm1(l$log_s[l$state[i],])
  q <- -expm1(log1p(-cfg$drop)/348)
  tags <- data.frame(release_date=.v1_tag_dates,end_date=.v1_tag_dates,fate="active")
  for (day in 1:.v1_tel$study_end) {
    dt <- .v1_origin+day
    id <- which(tags$fate=="active" & dt>tags$release_date)
    dead <- runif(length(id))<fail[.v1_tel$mo[day]]
    gone <- runif(length(id))<q
    tags$end_date[id[!dead]] <- dt
    tags$fate[id[gone]] <- "exited_censored"
    tags$fate[id[dead]] <- "dead"
  }
  tags$fate[tags$fate=="active"] <- "survived"
  tel <- v1_telemetry_counts(tags)
  set.seed(seed+7000000L)
  u <- matrix(runif(4),nrow=2)
  chk <- z[z$seed==seed,]
  stopifnot(all(chk$hyp==l$hyp),max(abs(chk$u-as.numeric(u)))<1e-12,
            max(abs(chk$truth-v1_demographic_targets(pred,"all")[chk$target]))<1e-10)
  list(survey=s,tel=tel,chao=1)
}
samples <- lapply(seeds,reconstruct)
jobs <- expand.grid(j=seq_along(samples),stage=c("train","full"),stringsAsFactors=FALSE)
job <- function(idx) {
  j <- jobs$j[idx]
  stage <- jobs$stage[idx]
  obs <- v1_fold(samples[[j]],stage)
  # Compute the actual production evidence and atom tables, without the
  # batched count code or its summation over demographic rows.
  rows <- lapply(seq_len(nrow(d)),function(i) {
    fit <- v1_marginal(x,lib[[i]],obs,a)
    atoms <- subset(v1_target_atoms(lib[[i]],fit),mapping=="all")
    atoms$logp <- log(atoms$posterior)+log(d$prior[i])+fit$log_ev
    atoms
  })
  g <- do.call(rbind,rows)
  w <- v1_softmax(g$logp)
  old <- z[z$seed==seeds[j] & z$stage==stage,]
  do.call(rbind,lapply(seq_len(nrow(old)),function(i) {
    ref <- old[i,]
    y <- g[[ref$target]]
    lo <- sum(w[y<ref$truth-1e-10])
    point <- sum(w[abs(y-ref$truth)<=1e-10])
    rank <- lo+point*ref$u
    data.frame(seed=seeds[j],stage=stage,target=ref$target,
               below_error=abs(lo-ref$below),mass_error=abs(point-ref$equal),
               rank_error=abs(rank-ref$rank))
  }))
}
ans <- do.call(rbind,v1_map(seq_len(nrow(jobs)),job,workers))
stopifnot(nrow(ans)==4L*length(seeds),max(ans[4:6])<1e-8)
dir.create("outputs/rank_direct",recursive=TRUE,showWarnings=FALSE)
write.csv(ans,"outputs/rank_direct/check.csv",row.names=FALSE)
cat(nrow(ans),"checks at fixed seeds, largest absolute error",max(ans[4:6]),"\n")
