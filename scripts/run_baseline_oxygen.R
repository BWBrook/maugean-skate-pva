source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
write <- baseline_arg()
baseline_spell_check()
panels <- baseline_panels(baseline_context())
z <- do.call(rbind, lapply(names(panels), function(id) {
  do.call(rbind, lapply(c("Jan", "Jul"), function(calendar) {
    baseline_oxygen_folds(panels[[id]], id, calendar)
  }))
}))
keys <- c("panel", "calendar", "layer", "zone", "rule", "threshold", "end_year")
stopifnot(!anyDuplicated(z[keys]), !anyNA(z))
# The probability of a one-month event (marginal Brier) is shared by
# both ensembles. A complete permutation of entire years is immaterial.
x <- panels$direct[, 1, 3]
y <- matrix(x, ncol = 12L, byrow = TRUE)
a <- baseline_oxygen_predict(y[-12, ], 40)
b <- baseline_oxygen_predict(y[11:1, ], 40)
stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-12)))
baseline_table(z, "oxygen-folds", write)
baseline_table(baseline_oxygen_summary(z), "oxygen-scores", write)
