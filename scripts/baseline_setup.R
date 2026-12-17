# New experiments use the author's isolated OpenPVA 2.4.1 library.
# Historical v1_context() and the V1 fingerprints remain at 2.4.0.
source("scripts/v1_setup.R")
source("R/v1_handoff.R")
source("R/v1_oxygen.R")

baseline_engine <- function() {
  if (!identical(as.character(utils::packageVersion("OpenPVA")), "2.4.1"))
    stop("Use the isolated OpenPVA 2.4.1 library for baseline work.", call. = FALSE)
  invisible(TRUE)
}
baseline_engine()
baseline_context <- function() {
  .build_v1_static_context(load_skate_parameters(), load_v1_monthly_forcing())
}
baseline_dir <- "docs/evidence/baseline"
baseline_table <- function(x, stem, write = FALSE, tol = 1e-8) {
  stopifnot(is.data.frame(x), nrow(x) > 0L, !anyDuplicated(names(x)),
            !any(vapply(x, function(a) is.numeric(a) && any(is.infinite(a)), logical(1))))
  rownames(x) <- NULL
  file <- file.path(baseline_dir, paste0(stem, ".csv"))
  if (write) write.csv(x, file, row.names = FALSE)
  stored <- read.csv(file, check.names = FALSE)
  if (!identical(names(x), names(stored)) || nrow(x) != nrow(stored))
    stop("Layout mismatch in ", file)
  for (key in names(x)) {
    a <- x[[key]]
    b <- stored[[key]]
    if (!identical(is.na(a), is.na(b))) stop("Missing-value mismatch in ", file, " / ", key)
    i <- !is.na(a)
    same <- if (is.numeric(a)) {
      all(abs(a[i] - b[i]) <= tol * pmax(1, abs(a[i])))
    } else all(a[i] == b[i])
    if (!same) stop("Discrepancy in ", file, " / ", key)
  }
  cat(stem, nrow(x), "rows checked\n")
  invisible(x)
}
baseline_arg <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && !identical(args, "--write")) stop("Optional argument: --write")
  length(args) > 0
}
