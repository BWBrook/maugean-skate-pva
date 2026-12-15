#!/usr/bin/env Rscript
# Factorial attribution of changes in H0 confusion, full period, same
# synthetic cases as the main audit. Conditional evidences follow exactly
# from posterior and prior mass of each subset of the joint finite grid.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
workers <- v1_workers(args)
root <- if (quick) "outputs/v1_ablation_quick" else "outputs/v1_ablation"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
ctx <- v1_context()
cases <- v1_cases(ctx, TRUE)
slopes <- if (quick) c(.01,.025,.05) else v1_slopes(ctx)
libs <- lapply(v1_libraries(ctx, small = quick, slopes = slopes, backgrounds = TRUE),
               v1_cache, nq = if (quick) 25L else 49L)
keep <- c("H0","retention580","retention600","steep","steep_repeat","flat_H0")
jobs <- expand.grid(case = keep, rep = seq_len(if (quick) 2L else 200L), stringsAsFactors = FALSE)
jobs$seed <- 870000L + (match(jobs$case, names(cases))-1L)*10000L + jobs$rep
masks <- lapply(libs, function(lib) {
  ref <- lib$z$replacement == 0
  slope <- abs(lib$z$slope - ctx$bundle$params$cpue_selectivity_slope) < 1e-10
  list(midpoint_only = slope & ref, add_slope = ref, add_background = slope, both = ref | !ref)
})
res <- v1_map(seq_len(nrow(jobs)), function(i) {
  job <- jobs[i, ]
  d <- v1_rep(ctx, cases[[job$case]], job$seed)
  ev <- vapply(names(libs), function(h) {
    fit <- v1_posterior(libs[[h]], d, retain = FALSE)
    vapply(masks[[h]], function(flag) {
      fit$log_ev + log(sum(fit$weights[flag])/mean(flag))
    }, numeric(1))
  }, numeric(4))
  stopifnot(all(is.finite(ev)))
  p <- t(apply(ev, 1, v1_softmax))
  data.frame(case = job$case, seed = job$seed, method = rownames(ev),
             top = colnames(ev)[max.col(ev, ties.method = "first")],
             pr_early = p[, "HE"] + p[, "HJ"], row.names = NULL)
}, workers)
a <- do.call(rbind,res)
a$early <- a$top %in% c("HE","HJ")
save <- function(x, name) write.csv(x,file.path(root,paste0(name,".csv")),row.names = FALSE)
save(a, "ablation-replicates")
tab <- v1_group(a,"case",function(d) {
  base <- subset(d, method == "midpoint_only")
  v1_group(d,"method",function(j) {
    k <- match(j$seed, base$seed)
    change <- j$early - base$early[k]
    data.frame(v1_prop(j$early), delta = mean(change), delta_mcse = sd(change)/sqrt(nrow(j)),
               mean_support = mean(j$pr_early))
  })
})
stopifnot(nrow(tab) == 4L*length(keep))
save(tab, "ablation")
print(tab[c("case","method","estimate","delta","delta_mcse")], digits = 3, row.names = FALSE)
