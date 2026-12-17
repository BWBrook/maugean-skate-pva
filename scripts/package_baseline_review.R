#!/usr/bin/env Rscript
# Local review copies. Use only the explicit list of committed files.
# This script neither contacts another service nor includes private data.
stopifnot(!length(commandArgs(trailingOnly = TRUE)))
git <- function(...) {
  a <- system2("git", c(...), stdout = TRUE)
  if (!is.null(attr(a, "status"))) stop("Git command failed")
  a
}
commit <- git("rev-parse", "HEAD")
stopifnot(length(commit) == 1L, grepl("^[a-f0-9]{40}$", commit))
verify <- system2(file.path(R.home("bin"), "Rscript"),
  c("--vanilla","scripts/check_baseline.R","--records"))
stopifnot(verify == 0L)
base <- "docs/evidence/baseline"
notes <- file.path(base, c("review.md", "design.md", "followup.md", "controls.md",
                           "methods.md", "README.md", "reproduce.md"))
manifest <- file.path(base, "manifest.csv")
records <- read.csv(manifest)
inputs <- read.csv("docs/evidence/v1-forecast/input-sha256.csv")
prior <- setdiff(inputs$input, c("training_object","OpenPVA_functions"))
figures <- git("ls-files", "--", "docs/figures/baseline-*.png")
paths <- unique(c(notes, manifest, records$path, prior, figures,
                  "LICENSE", "LICENSE-CONTENT", "CITATION.cff"))
stopifnot(length(figures) == 7L, length(prior) == 28L,
          all(grepl("^[a-zA-Z0-9_./-]+$",paths)), !any(grepl("..",paths,fixed = TRUE)),
          !any(grepl("^(archive|data-raw|local|outputs)/|ckmr|historical-observations", paths,
                     ignore.case = TRUE)),
          setequal(paths, git("ls-files","--",paths)),
          !length(git("diff","--name-only",commit,"--",paths)))
out <- file.path("outputs", "baseline", "review", substr(commit, 1L, 12L))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
archive <- file.path(out, "baseline-review.zip")
code <- system2("git", c("archive", "--format=zip", "--prefix=skate/",
                         "-o", archive, commit, "--", paths))
files <- utils::unzip(archive, list = TRUE)$Name
stopifnot(code == 0L, setequal(files[!endsWith(files, "/")], paste0("skate/",paths)))

# A separate reading copy for a reviewer without execution tools. Put
# the questions and source before the interpretation and results.
extract <- file.path(out, "baseline-review.md")
plain <- function(path) readLines(path, warn = FALSE, encoding = "UTF-8")
section <- function(path) {
  stopifnot(path %in% paths)
  c("", "----", "", paste("##", path), "", if (endsWith(path,".md")) plain(path) else
    c(if (endsWith(path, ".R")) "```r" else "```csv", plain(path), "```"), "")
}
files <- records$path
source_files <- files[grepl("^R/baseline_.*[.]R$|^scripts/(check|run)_baseline_.+[.]R$", files)]
compact <- file.path(base, paste0(c("equilibria","extra-checks","individual-feedback","calendar",
                                    "order","midpoints","duration-exposure","renewal"), ".csv"))
material <- c(notes[1:4], "data/parameter-evidence.csv","data/vital-rates.csv",
              source_files, compact, notes[5:6])
writeLines(c("# Maugean skate baseline review", "",
  paste("Public Git revision",commit), "",
  "This reading copy contains the brief, designs, parameter tables, selected R sources,",
  "compact outputs and interpretation. It cannot execute on its own. The accompanying",
  "ZIP contains the complete numerical test inputs and code. Links in this extract",
  "refer to paths in the original repository. Do not seek any external outcomes.",
  "", unlist(lapply(material, section), use.names = FALSE)), extract, useBytes = TRUE)
cat(length(paths), "public files in", archive, "\n")
print(tools::sha256sum(c(archive,extract)))
