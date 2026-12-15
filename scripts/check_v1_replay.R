#!/usr/bin/env Rscript
# Refit one replicate from every synthetic recovery / calibration cell
# with the final code. This is independent of the table assembly checks.
source("scripts/v1_setup.R")
workers <- v1_workers(commandArgs(trailingOnly=TRUE))
ctx <- v1_context()
RNGkind("Mersenne-Twister","Inversion","Rejection")
for (joint in c(FALSE,TRUE)) {
  root <- if (joint) "outputs/v1_joint" else "outputs/v1_synthetic"
  read_part <- function(x) read.csv(file.path(root,paste0(x,".csv")))
  cases <- v1_cases(ctx,joint)
  libs <- lapply(v1_libraries(ctx,backgrounds=joint,slopes=if (joint) v1_slopes(ctx) else NULL),
                 v1_cache,nq=49L)
  if (!joint) alt <- lapply(v1_libraries(ctx,fixed_l50=ctx$bundle$params$cpue_selectivity_l50_mm),
                            v1_cache,nq=49L)
  assert <- function(a,b,key) {
    t <- all.equal(a,b[names(a)],tolerance=1e-9,check.attributes=FALSE)
    if (!isTRUE(t)) stop(key,": ",paste(t,collapse=" "))
    TRUE
  }
  rows <- subset(read_part("replicates"),rep==83L)
  check <- v1_map(seq_len(nrow(rows)),function(i) {
    x <- rows[i,]
    r <- v1_recover(ctx, if (x$method=="fixed") alt else libs,cases[[x$case]],x$seed,
                    draws=4096L,mixture=joint)
    assert(r$summary,x,x$case)
  },workers)
  test <- subset(read_part("outer"),rep==119L)
  tests <- v1_map(seq_len(nrow(test)),function(i) {
    x <- test[i,]
    r <- v1_null_test(ctx,libs[[x$hyp]],cases[[x$case]],x$seed,x$B)
    assert(r,x,x$case)
  },workers)
  cat(root,":",sum(unlist(check)),"recovery rows and",sum(unlist(tests)),"outer tests reproduced\n")
  rm(libs)
  gc()
}
