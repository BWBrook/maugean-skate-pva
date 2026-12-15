#!/usr/bin/env Rscript
# Independent sample, bespoke to the revised conditional reference used for
# the power experiment. Compare the same simulated surveys with/without
# dated tag outcomes. HM and H0 form one count-and-length family.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly = TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
ctx <- v1_context()
RNGkind("Mersenne-Twister","Inversion","Rejection")
root <- if (quick) "outputs/v1_tags_quick" else "outputs/v1_tags"
dir.create(root, showWarnings = FALSE, recursive = TRUE)
hyps <- setdiff(.V1_HYPOTHESES,"HM")
libs <- setNames(lapply(hyps,function(h) {
  v1_cache(v1_analysis_library(ctx,h,small = quick),nq = 49L)
}),hyps)
cases <- v1_power_cases(ctx)
cases$long_event <- cases$HA
cases$long_event$pred <- v1_predict(ctx,cases$HA$z,cases$HA$cfg,7L)
n <- if (quick) 2L else 200L
jobs <- expand.grid(case = c(hyps,"long_event","steep","scatter"),rep = seq_len(n),
                    stringsAsFactors = FALSE)
jobs$seed <- 6600000L + match(jobs$case,names(cases))*10000L + jobs$rep
out <- v1_map(seq_len(nrow(jobs)),function(i) {
  j <- jobs[i,]
  d <- v1_rep(ctx,cases[[j$case]],j$seed)
  evaluate <- function(fold) {
    x <- v1_fold(d,fold)
    vapply(libs,function(lib) {
      a <- v1_posterior(lib,x,retain = FALSE)
      # Remove the entire telemetry likelihood from the posterior
      # density and renormalise. Validate against a blank-tag refit.
      ll <- v1_tag_mass(lib,x$tel)
      no_tags <- a$log_ev + v1_logsum(log(a$weights)-ll)
      if (j$rep == 1L) {
        blank <- x
        blank$tel <- NULL
        stopifnot(abs(no_tags - v1_posterior(lib,blank,retain = FALSE)$log_ev) < 1e-9)
      }
      c(tags = a$log_ev, survey = no_tags)
    },numeric(2))
  }
  train <- evaluate("train")
  full <- evaluate("full")
  do.call(rbind,lapply(1:2,function(k) {
    t <- train[k,]
    f <- full[k,]
    data.frame(case = j$case, seed = j$seed, method = rownames(train)[k],
               train = names(which.max(t)), full = names(which.max(f)),
               acute_train = sum(v1_softmax(t)[c("HA","HX")]),
               acute_full = sum(v1_softmax(f)[c("HA","HX")]),
               held = v1_logsum(f) - v1_logsum(t))
  }))
},workers)
a <- do.call(rbind,out)
stopifnot(!anyNA(a), !anyDuplicated(a[c("seed","method")]))
write.csv(a,file.path(root,"tag-replicates.csv"),row.names = FALSE)
tab <- v1_group(a,c("case","method"),function(x) {
  do.call(rbind,lapply(c("train","full"),function(k) {
    data.frame(stage = k,n = nrow(x),t(vapply(hyps,function(h) mean(x[[k]] == h),numeric(1))),
               acute_support = mean(x[[paste0("acute_",k)]]))
  }))
})
paired <- merge(subset(a,method == "tags"),subset(a,method == "survey"),
                by = c("case","seed"),suffixes = c("_with","_without"))
gain <- v1_group(paired,"case",function(d) {
  di <- d$held_with - d$held_without
  data.frame(mean_log_score_gain = mean(di), paired_mcse = sd(di)/sqrt(nrow(d)), n = nrow(d))
})
write.csv(tab,file.path(root,"tag-confusion.csv"),row.names = FALSE)
write.csv(gain,file.path(root,"tag-scores.csv"),row.names = FALSE)
print(subset(tab,stage == "full" & case %in% c("HA","HX","H0")),digits = 3,row.names = FALSE)
