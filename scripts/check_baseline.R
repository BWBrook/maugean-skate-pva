#!/usr/bin/env Rscript
# Offline entry point. Run from the project root in a separate 2.4.1
# library. With no arguments, verify all records and run compact checks.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L,
          all(args %in% c("--records","--full","--regenerate","--write-manifest")))
mode <- if (length(args)) args else "quick"
root <- "docs/evidence/baseline"
manifest <- file.path(root, "manifest.csv")
old <- "docs/evidence/v1-forecast/input-sha256.csv"
archived <- read.csv(old)
direct <- subset(archived, !input %in% c("training_object","OpenPVA_functions"))
check_hash <- function(path, sha256) {
  bad <- !file.exists(path) | unname(tools::sha256sum(path)) != sha256
  if (any(bad)) stop("Missing or changed file: ", paste(path[bad], collapse = ", "))
}
stopifnot(nrow(direct) == 28L, !anyDuplicated(direct$input))
check_hash(direct$input, direct$sha256)
cat("Verified the 28 original file inputs used by the historical study.\n")
if (mode == "--write-manifest") {
  # Write explicitly after review of intentional changes. Regenerating
  # the numerical evidence never updates the reference hashes.
  find <- function(folder, pattern) list.files(folder, pattern, full.names = TRUE)
  sources <- c(old, "R/v1_handoff.R", "R/v1_oxygen.R", "R/model_annual.R", "R/model_seasonal_native.R",
    "scripts/check_openpva_feedback.R", "docs/evidence/replacement.csv",
    "docs/evidence/density-scale.csv", "docs/evidence/v1-oxygen/matched-profiles.csv",
    file.path(root, c("design.md","followup.md","controls.md")),
    find("R","^baseline.*[.]R$"), find("scripts","^(run_|check_|plot_)?baseline.*[.]R$"))
  tables <- setdiff(find(root, "[.]csv$"), manifest)
  stopifnot(length(tables) == 21L, !anyDuplicated(c(sources, tables)))
  paths <- c(sort(sources, method = "radix"), sort(tables, method = "radix"))
  write.csv(data.frame(path = paths, sha256 = unname(tools::sha256sum(paths))),
            manifest, row.names = FALSE)
}
records <- read.csv(manifest)
stopifnot(all(grepl("^(R|scripts|docs/evidence)/[a-zA-Z0-9_./-]+$", records$path)),
          !any(grepl("..", records$path, fixed = TRUE)), !anyDuplicated(records$path),
          all(grepl("^[0-9a-f]{64}$", records$sha256)))
tables <- startsWith(records$path, paste0(root,"/")) & endsWith(records$path, ".csv")
stopifnot(sum(tables) == 21L)
regen <- mode == "--regenerate"
test <- if (regen) !tables | endsWith(records$path,"/engine.csv") else rep(TRUE, nrow(records))
check_hash(records$path[test], records$sha256[test])
cat("Verified", sum(test), "baseline files against the manifest.\n")
if (mode %in% c("--records","--write-manifest")) quit(save = "no")
stopifnot(identical(as.character(utils::packageVersion("OpenPVA")), "2.4.1"))
Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
run <- function(script, option = character()) {
  path <- file.path("scripts", paste0(script, ".R"))
  message("Running ", path, if (length(option)) paste("",option))
  code <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla",shQuote(path),option))
  if (code != 0L) stop("Failed in ", path, call. = FALSE)
}
run("check_baseline_engine", if (regen) "--figures")
run("check_baseline_contracts")
write <- if (regen) "--write"
samples <- if (regen) "--write" else if (mode == "--full") "--rerun"
run("run_baseline_regulation", write)
run("run_baseline_oxygen", write)
run("run_baseline_restart", samples)
run("check_baseline_discrepancy", samples)
run("check_baseline_individual", write)
if (regen || mode == "--full") {
  for (name in c("check_baseline_timing", "run_baseline_scale", "run_baseline_renewal",
                 "run_baseline_midpoints", "run_baseline_order", "run_baseline_stress")) run(name, write)
}
if (regen) {
  run("plot_baseline")
  # Float strings can differ across R or BLAS builds. The non-writing
  # --full mode compares values in clean sessions with explicit tolerances.
  check_hash(records$path[tables], records$sha256[tables])
  cat("All 21 numerical tables match the original bytes.\n")
}
cat("Baseline checks complete (", mode, ").\n", sep = "")
