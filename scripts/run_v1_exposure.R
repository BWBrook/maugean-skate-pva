#!/usr/bin/env Rscript
# Historical perturbations under the design in commit 75833c7. No fitting.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_oxygen.R")
source("R/v1_handoff.R")
source("R/v1_exposure.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
stopifnot(all(grepl("^--(workers=|quick$)",args)))
v1_lock_check()
ctx <- v1_context()
keys <- v1_exposure_rows()
design <- v1_exposure_fields(ctx)
codes <- names(design$fields)
if (quick) {
  mid <- unlist(lapply(split(seq_len(nrow(keys)),keys$hyp),function(i) i[ceiling(length(i)/2)]))
  keys <- keys[sort(mid),]
  codes <- c("F00","F63","narrow","pooled","paired","station","th1","F04","F32",
             "o5p03","o5m03","f2p13","f2m13","n5p12","n5m12")
}
groups <- design$meta[match(codes,design$meta$code),]
ids <- keys[c("component","state")]
message(nrow(keys)," histories, ",length(codes)," fields, ",nrow(keys)*length(codes)," projections")
contexts <- v1_exposure_contexts(ctx,design,codes)
stopifnot(identical(contexts$F00[[1]],ctx))
# Parallelise over biological rows. Split the grid into waves so a
# worker failure cannot silently remove a mechanism or a background.
one <- function(i) {
  a <- vapply(contexts,v1_exposure_endpoint,numeric(7),k=keys[i,],at=design$at)
  stopifnot(max(abs(a[-1,]-a[-1,1]))==0)
  y <- a[1,]
  if (keys$hyp[i] %in% c("H0","HA","HQ","HM"))
    stopifnot(max(abs(y/y["F00"]-1))<1e-11)
  base <- c(original="F00",fixed="F63",narrow="narrow")
  m <- groups$direction!=0
  effect <- (y[m]-y[base[groups$background[m]]])*groups$direction[m]
  stopifnot(all(effect>= -1e-10))
  y
}
trials <- seq_len(nrow(keys))
batches <- split(trials,(trials-1L)%/%max(72L,workers*4L))
values <- lapply(seq_along(batches),function(k) {
  rows <- v1_map(batches[[k]],one,workers)
  message("Wave ",k," of ",length(batches)," checked")
  do.call(rbind,rows)
})
y <- do.call(rbind,values)
stopifnot(all(is.finite(y)),all(y>0),identical(colnames(y),codes),nrow(y)==nrow(keys))
# Independent original endpoints at the paired field values.
old <- read.csv(file.path(.v1_exposure_root,"population.csv"))
id <- function(x) paste(x$component,x$state)
for (k in c(original="F00",fixed="F63",narrow="narrow")) {
  field <- switch(k,F00="original",F63="fixed",narrow="narrow")
  sub <- old[old$field==field,]
  stopifnot(max(abs(sub$mature[match(id(keys),id(sub))]-y[,k]))<1e-9)
}
for (i in which(!duplicated(keys$hyp))) {
  stopifnot(identical(one(i),y[i,]))
}
dest <- if (quick) "outputs/v1_exposure_quick" else "outputs/v1_exposure"
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
write.csv(groups,file.path(dest,"fields.csv"),row.names=FALSE)
for (name in unique(groups$group)) {
  rows <- data.frame(ids,y[,groups$group==name,drop=FALSE],row.names=NULL)
  write.csv(rows,file.path(dest,paste0(name,".csv")),row.names=FALSE)
}
message("Verified identical initial ledgers, neutral controls, monotonicity, prior endpoints and serial parity.")
