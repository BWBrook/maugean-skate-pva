#!/usr/bin/env Rscript
# Reproducible, synthetic-only inference audit. Run from the project root.
# --quick exercises every path without producing the full-study directory.
source("scripts/v1_setup.R")

args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
joint <- "--joint" %in% args
workers <- v1_workers(args)
root <- if (joint) "outputs/v1_joint" else "outputs/v1_synthetic"
if (quick) root <- paste0(root, "_quick")
dir.create(root, showWarnings = FALSE, recursive = TRUE)
save_table <- function(x, name) utils::write.csv(x, file.path(root, paste0(name, ".csv")),
                                                 row.names = FALSE, na = "NA")
n <- if (quick) 2L else 200L
n_null <- if (quick) 2L else 200L
B <- if (quick) 3L else 249L
nq <- if (quick) 25L else 49L
draws <- if (quick) 512L else 4096L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
ctx <- v1_context()
all_cases <- v1_cases(ctx, joint)
cases <- names(all_cases)[!startsWith(names(all_cases), "null_")]
cat(sprintf("V1 recovery, %d cases x %d, %d workers, %d refits per GOF test\n",
            length(cases), n, workers, B))
libs <- lapply(v1_libraries(ctx, small = quick, backgrounds = joint,
                            slopes = if (joint) v1_slopes(ctx) else NULL), v1_cache, nq = nq)
if (!joint) {
  fix <- lapply(v1_libraries(ctx, fixed_l50 = ctx$bundle$params$cpue_selectivity_l50_mm,
                             small = quick), v1_cache, nq = nq)
}
# On-grid origin validation is intentionally skipped for the reduced smoke grid.
if (!quick) for (h in .V1_HYPOTHESES) {
  z <- all_cases[[paste0("null_",h)]]$z
  if (joint) {
    z$replacement <- 0
    z$slope <- ctx$bundle$params$cpue_selectivity_slope
  }
  mat <- libs[[h]]$z
  exact <- Reduce("&", lapply(setdiff(names(z), "hyp"), function(nm) {
    if (is.na(z[[nm]])) is.na(mat[[nm]]) else abs(z[[nm]]-mat[[nm]]) < 1e-10
  }))
  stopifnot(sum(exact) == 1L)
}
save_table(v1_support(libs), "support")
design <- do.call(rbind, lapply(names(all_cases), function(nm) {
  a <- all_cases[[nm]]
  if (joint) a$z$replacement <- a$z$replacement %||% 0
  data.frame(case = nm, a$z, rate = a$rate, window_end = a$window_end, as.data.frame(a$cfg))
}))
save_table(design, "design")
# Pairs of free and fixed retention fits use identical simulated datasets.
# Different generators use separate seeds. Only the within-case comparison is paired.
jobs <- expand.grid(case = cases, rep = seq_len(n), stringsAsFactors = FALSE)
jobs$seed <- 870000L + (match(jobs$case, cases)-1L)*10000L + jobs$rep
jobs$method <- if (joint) "joint" else "free"
if (!joint) {
  fixed <- jobs[jobs$case %in% c("H0","retention580","retention600","steep"), ]
  fixed$method <- "fixed"
  jobs <- rbind(jobs, fixed)
}
results <- v1_map(seq_len(nrow(jobs)), function(i) {
  job <- jobs[i, ]
  gen <- all_cases[[job$case]]
  use <- if (job$method == "fixed") fix else libs
  a <- v1_recover(ctx, use, gen, job$seed, draws, mixture = joint)
  tag <- function(x) if (!is.null(x)) data.frame(case = job$case, method = job$method,
                                                 rep = job$rep, x)
  lapply(a, tag)
}, workers)
collect <- function(key) do.call(rbind, lapply(results, "[[", key))
sm <- collect("summary")
scores <- collect("scores")
param <- collect("params")
stopifnot(nrow(sm) == nrow(jobs), nrow(scores) == nrow(sm)*7L,
          !anyNA(sm), !anyNA(scores), !anyNA(param))
save_table(sm, "replicates")
save_table(scores, "scores")
save_table(param, "parameters")
out <- v1_summarise_recovery(sm)
save_table(out$confusion, "confusion")
save_table(out$predictive, "predictive")
save_table(v1_summarise_params(param), "parameter-recovery")
if (!joint) {
paired <- merge(sm[sm$method == "free", ], sm[sm$method == "fixed", ],
                by = c("case","seed"), suffixes = c("_free","_fixed"))
ret <- v1_group(paired, "case", function(d) {
  do.call(rbind, lapply(c("train","full"), function(stage) {
    f <- d[[paste0(stage,"_fixed")]] %in% c("HE","HJ")
    g <- d[[paste0(stage,"_free")]] %in% c("HE","HJ")
    data.frame(stage, n = nrow(d), fixed = mean(f), free = mean(g),
               difference = mean(g-f), paired_mcse = sd(g-f)/sqrt(nrow(d)))
  }))
})
save_table(ret, "retention")
}
cat(sprintf("Recovery complete for %d datasets and %d fitted design variants\n",
            nrow(unique(sm[c("case","seed")])), nrow(sm)))
flush.console()

# True nulls and structural stress cases on entirely fresh outer datasets.
# Balance nested cost across workers by deterministic permutation.
which_null <- c(paste0("null_", .V1_HYPOTHESES), "steep","noisy_sites","noisy_counts",
                "correlated","july","mix")
if (joint) which_null <- c(which_null, "flat_H0","steep_repeat")
jobs <- expand.grid(case = which_null, rep = seq_len(n_null), stringsAsFactors = FALSE)
jobs$seed <- 2100000L + (match(jobs$case, which_null)-1L)*10000L + jobs$rep
set.seed(71423L)
order_jobs <- sample.int(nrow(jobs))
oo <- v1_map(order_jobs, function(i) {
  j <- jobs[i, ]
  a <- all_cases[[j$case]]
  data.frame(case = j$case, rep = j$rep,
             v1_null_test(ctx, libs[[a$z$hyp]], a, j$seed, B))
}, workers)
tests <- do.call(rbind, oo[order(order_jobs)])
stopifnot(nrow(tests) == nrow(jobs), !anyNA(tests), !anyDuplicated(tests$seed),
          !length(intersect(tests$seed, sm$seed)))
save_table(tests, "outer")
cal <- v1_group(tests, c("case","hyp"), function(d) data.frame(B = B, v1_prop(d$reject)))
save_table(cal, "calibration")
print(cal, digits = 3, row.names = FALSE)
cat("Completed V1 recovery and independent outer calibration.\n")
