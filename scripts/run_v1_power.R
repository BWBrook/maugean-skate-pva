#!/usr/bin/env Rscript
# Synthetic-only cross-model refitted bootstrap. The test has a narrower
# conditioning set than the model-averaged predictive check (see protocol).
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
workers <- v1_workers(args)
ctx <- v1_context()
RNGkind("Mersenne-Twister","Inversion","Rejection")
root <- if (quick) "outputs/v1_power_quick" else "outputs/v1_power"
dir.create(root, showWarnings = FALSE, recursive = TRUE)
B <- if (quick) 2L else 249L
n <- if (quick) 2L else 100L
cases <- v1_power_cases(ctx)
libs <- setNames(lapply(.V1_HYPOTHESES, function(h) v1_analysis_library(ctx,h,small = quick)),
                 .V1_HYPOTHESES)
v1_assert_neutral(libs$H0,libs$HM)
libs <- lapply(libs,v1_prepare_profile)
jobs <- expand.grid(case = names(cases), rep = seq_len(n), stringsAsFactors = FALSE)
jobs$seed <- 5300000L + match(jobs$case,names(cases))*10000L + jobs$rep
batch <- if (quick) 2L else 10L
chunks <- split(seq_len(nrow(jobs)), (jobs$rep-1L) %/% batch)
cat(sprintf("%d independent samples, %d candidates, %d refits, %d workers\n",
            nrow(jobs), length(libs), B, workers))
for (k in seq_along(chunks)) {
  rows <- v1_map(chunks[[k]], function(i) {
    job <- jobs[i, ]
    data.frame(case = job$case, rep = job$rep,
               v1_power_one(ctx, libs, cases[[job$case]], job$seed, B))
  }, workers)
  write.csv(do.call(rbind,rows),file.path(root,sprintf("part%02d.csv", k)),row.names = FALSE)
  cat(sprintf("Completed batch %d/%d\n", k, length(chunks)))
  flush.console()
}
all <- do.call(rbind, lapply(seq_along(chunks), function(k) read.csv(file.path(root,sprintf("part%02d.csv",k)))))
stopifnot(nrow(all) == nrow(jobs)*7L, !anyNA(all), !anyDuplicated(all[c("case","rep","hyp")]))
joint <- v1_group(all, c("case","rep"), function(d) data.frame(hyp = "all", reject = all(d$reject)))
tab <- v1_group(rbind(all[c("case","rep","hyp","reject")],joint),c("case","hyp"),
                function(d) v1_prop(d$reject))
write.csv(tab,file.path(root,"power.csv"), row.names = FALSE)
print(xtabs(estimate ~ case + hyp, tab))
