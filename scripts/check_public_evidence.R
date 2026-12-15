#!/usr/bin/env Rscript
# One offline entry point. The full stochastic studies have separate
# drivers. The default checks compact evidence without changing it.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(all(args %in% c("--records","--git","--smoke")),
          !all(c("--records","--smoke") %in% args))
records <- read.csv("docs/evidence/v1-record-sha256.csv")
stopifnot(nrow(records)==36L,!anyDuplicated(records$path),
          sum(endsWith(records$path,".csv"))==28L,
          all(grepl("^docs/evidence/[a-zA-Z0-9_./-]+$",records$path)),
          !any(grepl("..",records$path,fixed=TRUE)),
          all(grepl("^[a-f0-9]{40}$",records$commit)),
          all(grepl("^[a-f0-9]{64}$",records$sha256)))
files <- records$path
bad <- which(!file.exists(files) | file.size(files)!=records$bytes |
             unname(tools::sha256sum(files))!=records$sha256)
if (length(bad)) stop("Missing or changed study record: ",paste(files[bad],collapse=", "))
cat("Verified 28 numerical tables and eight design documents against the recorded checksums.\n")

check_git <- function() {
  file <- tempfile()
  on.exit(unlink(file))
  for (i in seq_len(nrow(records))) {
    spec <- paste0(records$commit[i],":",records$path[i])
    code <- system2("git",c("cat-file","blob",shQuote(spec)),stdout=file)
    if (code!=0L) stop("No original Git object for ",spec)
    if (tools::sha256sum(file)!=records$sha256[i])
      stop("Mismatch with the original Git object for ",spec)
  }
  cat("All 36 records also match the cited Git objects.\n")
}
if ("--git" %in% args) check_git()
if ("--records" %in% args) quit(save="no")

# Run in separate R sessions to avoid dependence on previously defined
# functions, cached data or pseudo-random state.
Sys.setenv(OPENBLAS_NUM_THREADS=1,OMP_NUM_THREADS=1,MKL_NUM_THREADS=1)
run <- function(name,option=character()) {
  script <- file.path("scripts",paste0(name,".R"))
  cat(sprintf("%-36s ",name))
  out <- system2(file.path(R.home("bin"),"Rscript"),
    c("--vanilla",shQuote(script),option),stdout=TRUE,stderr=TRUE)
  if (!is.null(attr(out,"status"))) {
    cat("\n",paste(out,collapse="\n"),"\n",sep="")
    stop("Check failed in ",script,call.=FALSE)
  }
  cat("passed\n")
}
checks <- c("check_v1","check_v1_protocol","check_v1_cohorts","check_v1_archive",
            "check_v1_external","check_v1_review","check_v1_deployments","check_v1_duration",
            "summarise_v1_rank_check","summarise_v1_handoff","check_v1_handoff",
            "check_v1_oxygen","summarise_v1_oxygen_population",
            "check_v1_physical_scope","check_v1_exposure","check_v1_egg_evidence",
            "check_v1_timing","check_replacement")
for (name in checks) run(name)
run("run_v1_depth_weights","--check")
if ("--smoke" %in% args) {
  for (name in c("run_v1_rank_check","run_v1_handoff","run_v1_restart",
                 "run_v1_oxygen_population","run_v1_zone_diagnostic",
                 "run_v1_exposure","run_v1_depth_weights","run_v1_timing")) run(name,"--quick")
}
cat("Public evidence checks complete. See docs/evidence/v1-reproduction.md for the full studies.\n")
