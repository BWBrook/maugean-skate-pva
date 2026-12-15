#!/usr/bin/env Rscript
# Historical profile substitutions specified in commit 40f150e.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
source("R/v1_oxygen.R")
source("R/v1_oxygen_population.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
stopifnot(all(grepl("^--(workers=|quick$)",args)))
v1_lock_check()
root <- "docs/evidence/v1-oxygen"
ctx <- v1_context()
z <- read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv")
keys <- subset(z,mapping=="all" & calendar=="central")
stopifnot(nrow(keys)==360L,!anyDuplicated(keys[c("component","state")]))
panels <- v1_profile_panels(ctx,read.csv(file.path(root,"matched-profiles.csv")))
fields <- v1_oxygen_contexts(ctx,panels)
cal <- lapply(c("central","early","late"),function(k)
  lapply(fields,function(x) v1_timing(x,k)))
take <- if (quick) which(!duplicated(keys$hyp)) else seq_len(nrow(keys))
jobs <- expand.grid(row=take,calendar=1:3)
one <- function(i) v1_oxygen_path_test(keys[jobs$row[i],],cal[[jobs$calendar[i]]])
message(nrow(jobs)," calendar and biological rows with ",length(fields)," fields")
runs <- v1_map(seq_len(nrow(jobs)),one,workers)
n <- length(take)
for (i in seq_len(n)) stopifnot(identical(runs[[i]],runs[[n+i]]),
                                identical(runs[[i]],runs[[2*n+i]]))
check <- which(!duplicated(keys$hyp[take]))
stopifnot(identical(runs[check],lapply(check,one)))
raw <- do.call(rbind,runs[seq_len(n)])
dest <- if (quick) "outputs/v1_oxygen_quick" else "outputs/v1_oxygen"
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
write.csv(raw,file.path(dest,"population.csv"),row.names=FALSE)
s <- v1_oxygen_population_summary(raw,keys[take,])
if (!quick) {
  write.csv(s,file.path(dest,"population-summary.csv"),row.names=FALSE)
  print(subset(s,contrast=="fixed" & metric=="mature"),digits=4,row.names=FALSE)
}
cat("Each starting population, zero-effect control, alternative calendar and serial replay passed.\n")
