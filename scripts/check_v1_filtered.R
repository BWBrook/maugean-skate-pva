#!/usr/bin/env Rscript
# Post-lock consistency study. The pooled filtered size breakdown in
# Woolley et al. (2026) p. 17 spans both folds. Use the whole history
# only. No new claims about out-of-sample prediction.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
v1_lock_check()
args <- commandArgs(trailingOnly=TRUE)
stopifnot(all(grepl("^--(allocations$|workers=)",args)))
ctx <- v1_context()
obs <- read.csv("data/historical-observations.csv")
s <- v1_read_surveys()
stopifnot(identical(s$year,obs$year),identical(s$year,.V1_YEARS))
# Pooled filtered survey counts from the report. Treat the "larger"
# group as the complement of <600 among fish assigned a class.
filtered <- c(total=490,small=61,large=416,unknown=13)
raw <- obs$spatial_catch_total
stopifnot(sum(s$count)==filtered["total"],all(raw>=s$count),
          sum(s$juvenile)==66,sum(s$measured)==482,
          sum(filtered[-1])==filtered[1],all(s$measured<=raw))
# The larger-class total is identical in both sources. Under nesting no
# extra measured fish can belong to it. Enumerate how many extra small
# records occur each year, allowing unmeasured catches in each pool.
stopifnot(sum(s$measured-s$juvenile)==filtered["large"])
lower <- pmax(0,s$measured-s$count)
upper <- pmin(s$juvenile,raw-s$count)
stopifnot(all(upper>=lower))
comb <- as.matrix(expand.grid(Map(seq.int,lower,upper)))
extra <- comb[rowSums(comb)==sum(s$juvenile)-filtered["small"],,drop=FALSE]
stopifnot(nrow(extra)==4L)
alloc <- rbind(figure2=rep(0,6),extra)
cases <- c("figure2",paste0("nested_",1:nrow(extra)))
surveys <- lapply(seq_along(cases),function(i) {
  q <- transform(s,measured=measured-alloc[i,],juvenile=juvenile-alloc[i,])
  v1_validate_survey(q)
  if (i>1L) stopifnot(all(q$measured<=q$count),all(q$juvenile>=0),
                      sum(q$juvenile)==61,sum(q$measured)==477)
  q
})
table <- do.call(rbind,lapply(seq_along(cases),function(i)
  data.frame(case=cases[i],year=s$year,raw=raw,filtered=s$count,
             extra_small=alloc[i,],below=surveys[[i]]$juvenile,measured=surveys[[i]]$measured)))
out <- "outputs/v1_filtered"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(table,file.path(out,"allocations.csv"),row.names=FALSE)
print(t(extra))
if ("--allocations" %in% args) quit(save="no")

score <- readRDS("outputs/v1_hindcast/score.rds")
stopifnot(identical(score$stamp,v1_code_stamp(v1_input(ctx))),
          identical(score$full_hash,v1_data_hash(v1_input(ctx,TRUE))))
settings <- v1_settings(ctx)
fit <- score$run
d <- fit$design
one <- function(i) {
  key <- d[i,]
  z <- v1_analysis_library(v1_timing(ctx,key$calendar),key$hyp,window_end=key$window)
  f <- fit$pieces[[i]]$full_mass
  extra_mass <- vapply(surveys,function(q) v1_size_mass(z,q,settings)$total,
                       numeric(nrow(z$z)))
  stopifnot(max(abs(extra_mass[,1]-f$size))<1e-9,nrow(z$z)==key$structural_nodes)
  calc <- function(other) rowsum(exp(extra_mass+other),z$state,reorder=FALSE)*
    key$prior/nrow(z$z)
  list(survey=calc(f$counts),posterior=calc(f$counts+f$tag))
}
ix <- order(-d$structural_nodes)
done <- v1_map(ix,one,v1_workers(args))[order(ix)]
states <- subset(v1_atoms(fit),mapping=="all")
stopifnot(nrow(states)==1080L,sum(d$structural_nodes)==616410L)
summary <- do.call(rbind,lapply(c("survey","posterior"),function(key) {
  mass <- do.call(rbind,lapply(done,"[[",key))
  stopifnot(identical(as.integer(rownames(mass)),as.integer(states$state)))
  p <- sweep(mass,2,colSums(mass),"/")
  stopifnot(max(abs(p[,1]-states[[key]]))<1e-9)
  do.call(rbind,lapply(seq_along(cases),function(i) {
    w <- p[,i]
    hh <- tapply(w,states$hyp,sum)
    lambda <- states$lambda_endpoint
    data.frame(case=cases[i],conditioning=key,replacement=sum(w*states$replacement),
               p_decline=sum(w[lambda<1]),p_below_095=sum(w[lambda<.95]),
               median_lambda=v1_quantile(lambda,w,.5),
               median_survival=v1_quantile(states$survival,w,.5),
               as.list(hh),check.names=FALSE)
  }))
}))
stopifnot(nrow(summary)==10L,!anyNA(summary))
write.csv(summary,file.path(out,"filtered-sensitivity.csv"),row.names=FALSE)
print(summary,digits=5,row.names=FALSE)
