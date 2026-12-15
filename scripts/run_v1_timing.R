#!/usr/bin/env Rscript
# Temporal exposure diagnostic. Use --quick for a small threaded check.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
source("R/v1_oxygen.R")
source("R/v1_exposure.R")
source("R/v1_timing.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
stopifnot(all(grepl("^--(workers=[0-9]+|quick)$",args)))
v1_lock_check()
ctx <- v1_context()
fields <- v1_time_fields(ctx)
ref <- v1_time_reference()
keys <- subset(v1_exposure_rows(),hyp %in% c("HE","HJ","HX"))
stopifnot(nrow(keys)==268L)
if (quick) keys <- keys[!duplicated(keys$hyp,fromLast=TRUE),]
run <- function(i) v1_time_history(ctx,keys[i,],fields,ref,quick)
sets <- split(seq_len(nrow(keys)),(seq_len(nrow(keys))-1L)%/%max(72L,workers*4L))
rows <- lapply(seq_along(sets),function(k) {
  part <- v1_map(sets[[k]],run,workers)
  message("Verified wave ",k," of ",length(sets))
  part
})
values <- do.call(c,rows)
for (i in which(!duplicated(keys$hyp))) stopifnot(identical(values[[i]],run(i)))
q <- do.call(rbind,values)
ids <- c("component","state","panel","clock","weight","cell")
stopifnot(!anyDuplicated(q[ids]),nrow(q)==if (quick) 90L else 30564L,
          all(q$response>0),max(q$err)<1e-9,
          max(q$agreement,na.rm=TRUE)<1e-9)
known <- (q$hyp=="HJ" & q$clock=="measured") | (q$hyp!="HJ" & q$weight==.5)
stopifnot(identical(is.finite(q$agreement),known))
if (!quick) stopifnot(sum(known)==10188L)
dest <- if (quick) "outputs/v1_timing_quick" else "outputs/v1_timing"
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
write.csv(q,file.path(dest,"timing.csv"),row.names=FALSE)
cat(nrow(q),"paired exposures verified. Max forward/backward error",max(q$err),
    "and maximum difference from",2*sum(known),"existing endpoints",
    max(q$agreement,na.rm=TRUE),"\n")
