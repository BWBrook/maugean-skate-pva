#!/usr/bin/env Rscript
# Reconstruct every reported error from integer census totals. This
# script also runs in a public checkout without the original simulations.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
export <- length(args)>0L
root <- "docs/evidence/v1-handoff"
if (export) dir.create(root,recursive=TRUE,showWarnings=FALSE)
file <- function(name) file.path(root,paste0(name,".csv"))
same <- function(x,y) {
  stopifnot(identical(names(x),names(y)),
            isTRUE(all.equal(x,y,check.attributes=FALSE,tolerance=1e-9)))
}
get_table <- function(name) {
  dest <- file(name)
  if (export) {
    source <- file.path("outputs",if (name=="restart") "v1_restart" else "v1_handoff",basename(dest))
    if (!file.exists(dest)) stopifnot(file.copy(source,dest))
    same(read.csv(source),read.csv(dest))
  }
  read.csv(dest)
}
design <- get_table("design")
data <- get_table("replicates")
summary <- get_table("summary")
stopifnot(nrow(design)==12L,!anyDuplicated(design$case),nrow(data)==3072L,
          nrow(summary)==252L,all(summary$n==3177L),all(summary$reps==256L),
          all(table(data$case)==256L),!anyDuplicated(data[1:2]),
          !anyDuplicated(c(data$seed,data$seed+1000000L)),!anyDuplicated(summary[1:2]),
          all(data$seed==51000000L+1000L*match(data$case,design$case)+data$rep),
          all(data$rep %in% 1:256),all(data[-(1:3)]>=0),
          all(data[-(1:3)]==floor(as.matrix(data[-(1:3)]))))
for (k in design$case) {
  r <- data[data$case==k,-(1:3)]
  g <- summary[summary$case==k,]
  stopifnot(identical(names(r),g$target))
  means <- colMeans(r)
  se <- sqrt((colMeans(r^2)-means^2)/(nrow(r)-1))
  err <- means-g$expected
  stopifnot(max(abs(g$average-means),abs(g$mcse-se),abs(err-g$error),
                abs(err/g$expected-g$relative),abs(err/se-g$z))<1e-8,
            max(abs(g$z))<=4.5,all(se>0))
}
print(summary[c(which.max(abs(summary$z)),which.max(abs(summary$relative)),
                which.max(abs(summary$error))),],digits=5,row.names=FALSE)

# An equal-size stable restart changes proportions. Within each state a
# common abundance scale cancels. Quantiles here summarise the discrete
# distribution of differences across states, not Monte Carlo uncertainty.
boundary <- get_table("restart")
truth <- read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv")
x <- subset(truth,mapping=="all")
stopifnot(nrow(boundary)==1080L,!anyDuplicated(boundary[1:2]),!anyNA(boundary),
          all(x$component==boundary$component & x$state==boundary$state),
          max(boundary[3:5])<1e-8,all(boundary[6:15]>0))
vars <- c("females","young","wha","eggs","potential_hatch")
stopifnot(identical(names(boundary)[6:10],vars),
          all(boundary$potential_hatch<=boundary$eggs),
          all(boundary$reset_potential_hatch<=boundary$reset_eggs))
for (k in 0:1) stopifnot(nrow(unique(boundary[x$replacement==k,11:15]))==1L)
bind <- function(keys,f) do.call(rbind,lapply(keys,f))
q <- function(x,w,p) {
  i <- order(x)
  x[i][which(cumsum(w[i])>=p*sum(w))[1]]
}
sets <- list(all=rep(TRUE,nrow(x)),higher=x$replacement==0,replacement=x$replacement==1)
tab <- bind(names(sets),function(k) {
  id <- sets[[k]]
  bind(c("prior","survey","posterior"),function(key) {
    wt <- x[[key]][id]
    w <- wt/sum(wt)
    bind(vars,function(name) {
      carry <- boundary[[name]][id]
      reset <- boundary[[paste0("reset_",name)]][id]
      delta <- reset/carry-1
      data.frame(group=k,conditioning=key,metric=name,group_weight=sum(wt),
                 mean_original=sum(w*carry),mean_reset=sum(w*reset),
                 p05=q(delta,w,.05),p50=q(delta,w,.50),p95=q(delta,w,.95),
                 mean_abs=sum(w*abs(delta)),over_10pct=sum(w[abs(delta)>.10]),
                 min=min(delta),max=max(delta))
    })
  })
})
if (export && !file.exists(file("reset-summary")))
  write.csv(tab,file("reset-summary"),row.names=FALSE)
same(tab,read.csv(file("reset-summary")))
print(subset(tab,conditioning=="posterior",
             select=c(group,metric,mean_original,mean_reset,p05,p50,p95,over_10pct)),digits=4,row.names=FALSE)
cat("Recomputed all 252 comparisons from 3072 replays and restart diagnostics for 1080 states\n")
