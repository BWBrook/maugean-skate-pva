#!/usr/bin/env Rscript
# Exploratory follow-up prompted by the sign change in HJ. For each
# depth definition evaluate the 2^3 possible zone substitutions. Use
# ordinary traced population totals independently of the transfer code.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_oxygen.R")
source("R/v1_oxygen_population.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
stopifnot(all(grepl("^--(workers=|quick$)",args)))
v1_lock_check()
root <- "docs/evidence/v1-oxygen"
ctx <- v1_context()
panels <- v1_profile_panels(ctx,read.csv(file.path(root,"matched-profiles.csv")))
fields <- v1_oxygen_contexts(ctx,panels)
k <- subset(read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv"),
            mapping=="all" & calendar=="central" & hyp=="HJ")
r <- read.csv(file.path(root,"population.csv"))
stopifnot(nrow(k)==30L,!anyDuplicated(k[c("juv_half","replacement")]))
if (quick) k <- k[k$juv_half==ctx$bundle$params$v1_juv_half_pct,]
calendar <- format(ctx$forcing$dates,"%Y-%m")
t0 <- match("2013-12",calendar)
t1 <- match("2023-12",calendar)
stopifnot(t1-t0==120L)
on <- as.matrix(expand.grid(th=0:1,sb=0:1,wha=0:1))
label <- apply(on,1,paste0,collapse="")
# All six orders of adding zones. A binary mask gives the field index.
orders <- rbind(c(1,2,3),c(1,3,2),c(2,1,3),c(2,3,1),c(3,1,2),c(3,2,1))
stopifnot(identical(as.numeric(on%*%c(1,2,4)),as.numeric(0:7)))
inputs <- function(field) {
  lapply(seq_len(nrow(on)),function(i) {
    f <- ctx$forcing
    which_zone <- which(on[i,]==1L)
    if (length(which_zone))
      f$do_pct[,which_zone,2:3] <- fields[[field]]$forcing$do_pct[,which_zone,2:3]
    x <- .build_v1_static_context(ctx$bundle,f,effort=ctx$survey_eff)
    list(x,v1_replacement(x))
  })
}
inputs_by_field <- list(fixed=inputs("fixed"),narrow=inputs("narrow"))
tasks <- expand.grid(i=seq_len(nrow(k)),field=names(inputs_by_field),stringsAsFactors=FALSE)
one <- function(t) {
  g <- k[tasks$i[t],]
  name <- tasks$field[t]
  endpoint <- vapply(inputs_by_field[[name]],function(cases) {
    x <- cases[[1L+g$replacement]]
    h <- v1_project(x,juv_half=g$juv_half,trace=TRUE)$history
    1000*h[t1,"mat"]/h[t0,"free"]
  },numeric(1))
  origin <- r[r$component==g$component & r$state==g$state,]
  old <- origin$mature[match(c("original",name),origin$field)]
  stopifnot(max(abs(endpoint[c(1,8)]-old))<1e-9)
  marginal <- t(apply(orders,1,function(ord) {
    path <- 1+c(0,cumsum(2^(ord-1)))
    diff(endpoint[path])[order(ord)]
  }))
  delta <- endpoint[8]-endpoint[1]
  stopifnot(max(abs(rowSums(marginal)-delta))<1e-10)
  mean_change <- colMeans(marginal)
  # Independent equal-order formula. A particular predecessor set of size
  # k among the other two zones has probability 1/(3 choose(2,k)).
  for (j in 1:3) {
    ix <- which(on[,j]==0L)
    weight <- 1/(3*choose(2,rowSums(on[ix,,drop=FALSE])))
    stopifnot(abs(sum(weight*(endpoint[ix+2^(j-1)]-endpoint[ix]))-mean_change[j])<1e-10)
  }
  names(endpoint) <- paste0("n_",label)
  detail <- c(th=mean_change[1],sb=mean_change[2],wha=mean_change[3],
              min_th=min(marginal[,1]),max_th=max(marginal[,1]),
              min_sb=min(marginal[,2]),max_sb=max(marginal[,2]),
              min_wha=min(marginal[,3]),max_wha=max(marginal[,3]))
  data.frame(g[c("component","state","juv_half","replacement")],field=name,
             t(endpoint),change=delta,t(detail),row.names=NULL)
}
result <- do.call(rbind,v1_map(seq_len(nrow(tasks)),one,workers))
stopifnot(max(abs(result$th+result$sb+result$wha-result$change))<1e-9,
          identical(result[1,],one(1)))
dest <- if (quick) "outputs/v1_oxygen_quick" else "outputs/v1_oxygen"
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
write.csv(result,file.path(dest,"zone-diagnostic.csv"),row.names=FALSE)
print(subset(result,juv_half %in% c(25,37,52),
             select=c(juv_half,replacement,field,n_000,n_111,change,th,sb,wha)),
      digits=4,row.names=FALSE)
cat("Both endpoints and all six zone substitution orders agree with the paired comparison.\n")
