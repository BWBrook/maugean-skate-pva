source("scripts/baseline_setup.R")
source("R/baseline_regulation.R")
write <- baseline_arg()
b <- load_skate_parameters()
p <- b$params
K <- p$k_harbour_free_swimming
horizon <- p$horizon_years
stopifnot(horizon == 27L)
grid <- read.csv("docs/evidence/replacement.csv")
stopifnot(nrow(grid) == 10, !anyDuplicated(grid[1:3]))
equilibria <- shocks <- histories <- list()
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  levels <- if (g$cap == p$max_age) c("operational", "middle", "replacement") else "operational"
  for (level in levels) {
    l <- baseline_life(b, g$cap, g$maturity, g$mortality, level)
    if (level == "operational") stopifnot(abs(l$r0 - g$R0) < 1e-10,
                                          abs(l$annual - g$lambda_year) < 1e-10)
    options <- if (level == "replacement") {
      data.frame(curve = "none", locus = "none")
    } else expand.grid(curve = c("BH", "Ricker"), locus = c("fertility", "nursery"),
                       stringsAsFactors = FALSE)
    for (k in seq_len(nrow(options))) {
      dd <- baseline_feedback(options$curve[k], options$locus[k], K, l$r0)
      x <- baseline_equilibrium(l, dd)
      initial <- baseline_counts(l, x)
      stopifnot(abs(initial[1] - K) < 1e-9, max(abs(baseline_step(l, dd, x) - x)) < 1e-9)
      # Rescaling is tested off equilibrium with the egg inventory intact.
      perturbed <- x
      perturbed[l$free] <- .5 * x[l$free]
      factor <- 6.25
      dd2 <- baseline_feedback(dd$curve, dd$locus, K * factor, l$r0)
      stopifnot(max(abs(baseline_step(l, dd2, perturbed*factor)/factor -
                        baseline_step(l, dd, perturbed))) < 1e-9)
      jac <- baseline_jacobian(l, dd, x)
      roots <- eigen(jac, only.values = TRUE)$values
      lead <- roots[which.max(Mod(roots))]
      if (level == "replacement") stopifnot(abs(Mod(lead) - 1) < 1e-9)
      id <- length(equilibria)+1L
      equilibria[[id]] <- data.frame(id, g[1:3], level, options[k, ], H = l$H, R0 = l$r0,
                                      lambda_zero = l$annual, t(initial),
                                      rho_year = Mod(lead)^12, angle_month = abs(Arg(lead)))
      for (shock in c("fish", "all")) {
        res <- baseline_recovery(l, dd, x, shock, horizon)
        if (level == "replacement" && shock == "all")
          stopifnot(max(abs(as.matrix(res$trace[-1]) - .5)) < 1e-10)
        shocks[[length(shocks)+1L]] <- data.frame(id, shock, res$summary)
        histories[[length(histories)+1L]] <- data.frame(id, shock, res$trace)
      }
    }
  }
}
eq <- do.call(rbind, equilibria)
stopifnot(nrow(eq) == 50)
baseline_table(eq, "equilibria", write)
baseline_table(do.call(rbind, shocks), "recovery", write)
baseline_table(do.call(rbind, histories), "recovery-annual", write)
