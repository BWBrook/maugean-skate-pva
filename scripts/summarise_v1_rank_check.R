#!/usr/bin/env Rscript
# Compute all calibration summaries directly from the compact rank record.
# By default verify the published tables, with --export read the raw runs.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
export <- length(args)>0L
root <- "docs/evidence/v1-audit"
read <- function(name) read.csv(file.path(root,paste0(name,".csv")))
save_or_check <- function(x,name) {
  p <- file.path(root,paste0(name,".csv"))
  if (export && !file.exists(p)) write.csv(x,p,row.names=FALSE)
  stopifnot(identical(names(x),names(read(name))),
            isTRUE(all.equal(x,read(name),tolerance=1e-10,check.attributes=FALSE)))
}
get <- function(key) {
  if (export) read.csv(file.path("outputs",paste0("rank_",key),"ranks.csv"))
  else read(paste0("rank-",key))
}
old <- subset(read("calibration-replicates"),case=="prior")
replay <- get("replay")
z <- get("replication")
targets <- c("lambda_endpoint","survival")
stages <- c("train","full")
validate <- function(x,seeds) {
  stopifnot(nrow(x)==length(seeds)*4L,!anyNA(x),setequal(unique(x$seed),seeds),
            !anyDuplicated(x[c("seed","target","stage")]),
            setequal(x$stage,stages),setequal(x$target,targets),
            all(x$u>0 & x$u<1),all(x$below>=0 & x$equal>0 & x$below+x$equal<=1+1e-10),
            max(abs(x$rank-x$below-x$u*x$equal))<1e-10,
            all(x$covered==(x$below<=.95 & x$below+x$equal>=.05)))
  a <- subset(x,stage=="train")
  b <- subset(x,stage=="full")
  check <- c("seed","target","hyp","truth")
  stopifnot(all(a[check]==b[check]))
}
stopifnot(nrow(old)==200L)
validate(replay,old$seed[c(1,74,133,200)])
validate(z,31000000L+1:1000)
for (target in targets) {
  d <- replay[replay$stage=="train" & replay$target==target,]
  ix <- match(d$seed,old$seed)
  prior_rank <- if (target=="survival") old$rank_survival else old$rank_lambda
  stopifnot(nrow(d)==4L,all(d$hyp==old$truth[ix]),
            max(abs(d$rank-prior_rank[ix]))<1e-8)
}
save_or_check(replay,"rank-replay")
save_or_check(z,"rank-replication")
central <- function(u) u>=.05 & u<=.95
z$central <- central(z$rank)
# Additional sensitivity to the random tie-breaker. Average analytically
# over u, holding truth and the recovered probability mass fixed.
cdf <- function(t) pmax(0,pmin(1,(t-z$below)/z$equal))
z$integrated <- cdf(.95)-cdf(.05)
se <- function(x) sd(x)/sqrt(length(x))
with_each <- function(fn) {
  do.call(rbind,lapply(targets,function(t) do.call(rbind,lapply(stages,function(stage) {
    d <- z[z$stage==stage & z$target==t,]
    stopifnot(nrow(d)==1000L)
    data.frame(target=t,stage=stage,fn(d))
  }))))
}
metrics <- c("rank","central","covered","integrated")
summary <- with_each(function(d) {
  m <- vapply(d[metrics],mean,numeric(1))
  e <- vapply(d[metrics],se,numeric(1))
  names(e) <- paste0(names(m),"_mcse")
  data.frame(n=nrow(d),low=sum(d$rank<.05),high=sum(d$rank>.95),
             as.list(m),as.list(e),mean_tie_mass=mean(d$equal))
})
histogram <- with_each(function(d) {
  g <- tabulate(pmin(9L,floor(d$rank*10))+1L,10)
  stopifnot(sum(g)==nrow(d))
  data.frame(lower=(0:9)/10,upper=(1:10)/10,frequency=g)
})
paired <- do.call(rbind,lapply(targets,function(t) {
  d <- z[z$target==t,]
  a <- d[d$stage=="train",]
  b <- d[d$stage=="full",]
  stopifnot(all(a$seed==b$seed))
  do.call(rbind,lapply(metrics,function(key) {
    u <- b[[key]]-a[[key]]
    data.frame(target=t,metric=key,n=length(u),change=mean(u),mcse=se(u))
  }))
}))
save_or_check(summary,"rank-summary")
save_or_check(histogram,"rank-histogram")
save_or_check(paired,"rank-paired")
print(summary,digits=4,row.names=FALSE)
print(paired,digits=4,row.names=FALSE)
cat("Four earlier seed replays and 1,000 independent, paired histories verified\n")
