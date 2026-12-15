#!/usr/bin/env Rscript
# Compare quadrature accuracy with genuine sensitivity to alternative
# discrete supports. Only synthetic observations enter this script.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
workers <- v1_workers(args)
ctx <- v1_context()
cases <- v1_cases(ctx, TRUE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
truth <- c(.V1_HYPOTHESES, "flat_H0", "flat_HQ", "steep_repeat", "mix", "weak_juvenile")
if (quick) truth <- c("H0", "HX")
sets <- lapply(seq_along(truth), function(i) v1_rep(ctx, cases[[truth[i]]], 4330000L+i))
root <- if (quick) "outputs/v1_resolution_quick" else "outputs/v1_resolution"
dir.create(root, showWarnings = FALSE, recursive = TRUE)

# A different, equally weighted discrete support is a different prior.
# Keep each midpoint perturbation separate. For the process grid use
# only the midpoints plus endpoints to avoid a joint explosion of axes.
alternate <- function(grid, which_grid) {
  if (which_grid == "primary") return(grid)
  v <- lapply(grid, unique)
  keys <- switch(which_grid, midpoint = "l50", slope = "slope",
                 mechanism = setdiff(names(v), c("hyp","slope","l50","replacement","pulse")))
  for (k in keys) {
    x <- v[[k]]
    if (length(x) > 1L) {
      y <- head(x, -1L) + diff(x)/2
      v[[k]] <- sort(unique(c(if (which_grid == "mechanism") range(x) else x, y)))
    }
  }
  do.call(expand.grid, c(v, list(KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)))
}

# Slice an already projected library. Each block carries its original
# number of atoms when normalising the integral across blocks.
evidence <- function(lib, nq) {
  n <- nrow(lib$z)
  width <- if (quick) 100L else 12000L
  blocks <- split(seq_len(n), (seq_len(n)-1L) %/% width)
  e <- lapply(blocks, function(ix) {
    part <- lib
    part$z <- lib$z[ix, , drop = FALSE]
    part$state <- lib$state[ix]
    for (nm in c("mu","log_j","log_ad","alpha","beta","lbeta0")) {
      part[[nm]] <- lib[[nm]][ix, , drop = FALSE]
    }
    part <- v1_cache(part, nq)
    vapply(sets, function(d) {
      train <- v1_posterior(part, v1_fold(d, "train"), retain = FALSE)$log_ev
      full <- v1_posterior(part, d, retain = FALSE)$log_ev
      c(train, full) + log(length(ix)/n)
    }, numeric(2))
  })
  e <- do.call(cbind, lapply(e, as.vector))
  apply(e, 1, function(x) max(x) + log(sum(exp(x-max(x)))))
}

# The synthetic studies are rerun on a set disjoint from the recovery and
# calibration seeds. No selection decisions are made from the holdout here.
base_grids <- c("primary","midpoint","slope","mechanism")
jobs <- expand.grid(hyp = .V1_HYPOTHESES, grid = base_grids, stringsAsFactors = FALSE)
jobs <- jobs[!(jobs$hyp == "H0" & jobs$grid == "mechanism"), ]
# Distribute the more expensive HX variants over workers.
jobs <- jobs[order(match(jobs$hyp, rev(.V1_HYPOTHESES))), ]
rows <- v1_map(seq_len(nrow(jobs)), function(i) {
  job <- jobs[i, ]
  main <- v1_grid(ctx, job$hyp, small = quick, backgrounds = TRUE, slopes = v1_slopes(ctx))
  z <- alternate(main, job$grid)
  lib <- v1_library(ctx, job$hyp, grid = z)
  do.call(rbind, lapply(if (job$grid == "primary") c(49L,97L) else 49L, function(nq) {
    ev <- evidence(lib, nq)
    # Direct small-grid cross-check of the batched reduction.
    if (quick) {
      check <- v1_posterior(v1_cache(lib,nq), sets[[1L]])$log_ev
      stopifnot(abs(check - ev[2]) < 1e-10)
    }
    data.frame(hyp = job$hyp, grid = if (nq == 97L) "quadrature" else job$grid,
               nq, nodes = nrow(z), truth = rep(truth, each = 2L),
               fold = rep(c("train","full"), length(truth)), log_ev = ev)
  }))
}, workers)
a <- do.call(rbind, rows)
a <- rbind(a, transform(subset(a, hyp == "H0" & grid == "primary"), grid = "mechanism"))
stopifnot(nrow(a) == length(truth)*2L*7L*5L, !anyNA(a))
a <- a[order(a$truth, a$fold, a$grid, a$hyp), ]
write.csv(a, file.path(root,"evidence.csv"), row.names = FALSE)
s <- v1_group(a, c("truth","fold"), function(d) {
  base <- subset(d, grid == "primary")
  i <- which.max(base$log_ev)
  v1_group(d, "grid", function(b) {
    x <- b$log_ev[match(base$hyp,b$hyp)]
    data.frame(max_log_error = max(abs(x-base$log_ev)),
               max_prob_change = max(abs(v1_softmax(x) - v1_softmax(base$log_ev))),
               top = base$hyp[i], alt = base$hyp[which.max(x)])
  })
})
write.csv(s, file.path(root, "resolution.csv"), row.names = FALSE)
print(v1_group(s, "grid", function(x) {
  data.frame(max_log_diff = max(x$max_log_error), max_prob_diff = max(x$max_prob_change),
             changed = sum(x$top != x$alt), n = nrow(x))
}), row.names = FALSE, digits = 4)
