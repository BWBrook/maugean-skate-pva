#!/usr/bin/env Rscript
# Source diagnostics only. No fitting of the monitoring data or likelihood
# weighting of the reported seasonal CPUE / sex-specific lengths.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
args <- commandArgs(trailingOnly = TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
ctx <- v1_context()
v1_check_sources(ctx)
root <- if (quick) "outputs/v1_diagnostics_quick" else "outputs/v1_diagnostics"
dir.create(root, showWarnings = FALSE, recursive = TRUE)
save_table <- function(x, name) write.csv(x, file.path(root, paste0(name, ".csv")), row.names = FALSE)
tel <- read.csv("data/telemetry-2019-individuals.csv")
save_table(v1_telemetry_sensitivity(ctx, tel), "telemetry")
save_table(v1_anchor_diagnostic(ctx), "background")
save_table(v1_length_bounds(), "length-bounds")
obs <- v1_observed_contrasts(ctx)
jobs <- expand.grid(hyp = .V1_HYPOTHESES, calendar = c("central","early","late"),
                    stringsAsFactors = FALSE)
# Parallelise by calendar to spread the largest models over workers.
rows <- v1_map(unique(jobs$calendar), function(cal) {
  x <- v1_timing(ctx, cal)
  do.call(rbind, lapply(.V1_HYPOTHESES, function(h) {
    lib <- v1_analysis_library(x, h, small = quick)
    v1_ranges(lib, cal)
  }))
}, workers)
ranges <- do.call(rbind, rows)
ranges$observed <- unname(unlist(obs)[ranges$contrast])
stopifnot(!anyNA(ranges), nrow(ranges) == 210L)
save_table(ranges, "diagnostic-ranges")
print(ranges[ranges$calendar == "central" & ranges$contrast == "sw_ratio_2025_2022", ],
      digits = 4, row.names = FALSE)
