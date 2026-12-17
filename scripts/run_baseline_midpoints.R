source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_renewal.R")
source("R/baseline_timing.R")
write <- baseline_arg()
ctx <- baseline_context()
panels <- baseline_panels(ctx)
original <- read.csv(file.path(baseline_dir, "renewal.csv"))
reference <- subset(original, series == "chronological" & scenario == "reference")
timing <- midpoints <- list()
for (panel in names(panels)) {
  message("Timing and midpoint checks on ", panel)
  a <- panels[[panel]]
  for (h in c("none", "egg", "juvenile", "both")) {
    ref <- reference[reference$panel == panel & reference$response == h, ]
    mixed <- baseline_mixture(ctx, a, h, ref$juvenile_half, TRUE, verify = TRUE)
    stopifnot(nrow(ref) == 1L)
    if (h == "none") stopifnot(abs(mixed$rho-ref$rho) < 1e-9)
    timing[[length(timing)+1L]] <- data.frame(panel, response = h, fixed = ref$yield_star,
      mixed = mixed$yield, pct_change = 100*(mixed$yield/ref$yield_star-1),
      cycle_error = mixed$cycle)
  }
  for (maturity in c("p_mature", "p_mature_vbgf")) {
    x <- .build_v1_static_context(ctx$bundle, ctx$forcing, maturity_col = maturity)
    for (response in c("juvenile", "both")) for (varying in c(FALSE, TRUE)) {
      midpoints[[length(midpoints)+1L]] <- data.frame(panel, maturity, response, varying,
        baseline_midpoint(x, a, response, varying))
    }
  }
}
baseline_table(do.call(rbind, timing), "duration-exposure", write)
baseline_table(do.call(rbind, midpoints), "midpoints", write)
