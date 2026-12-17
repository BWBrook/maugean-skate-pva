# Proportional perturbations of benign equilibria. The experimental
# animals have the age structure of their own density treatment.
source("scripts/baseline_setup.R")
source("R/baseline_regulation.R")
write <- baseline_arg()
ctx <- baseline_context()
b <- ctx$bundle
p <- b$params
K0 <- p$k_harbour_free_swimming
N0 <- p$n0_2014_free_swimming
L0 <- p$v1_gear_cut_mm
grid <- function(key) sort(c(v1_limits(ctx, key), p[[key]]))
capacity <- grid("k_harbour_free_swimming")
anchors <- grid("n0_2014_free_swimming")
cuts <- grid("v1_gear_cut_mm")
life <- baseline_life(b, p$max_age, "p_mature", "cap_only", "operational")
eq <- subset(read.csv(file.path(baseline_dir, "equilibria.csv")),
             maturity == "p_mature" & level == "operational" & cap == p$max_age)
old <- subset(read.csv("docs/evidence/density-scale.csv"), curve == "Beverton_Holt")
stopifnot(nrow(eq) == 4L, nrow(old) == 2L, all(old$K == K0), old$N[old$mapping=="all"] == N0,
          length(ctx$tl) == length(life$free))
# Free swimmers and mature females at the final census. Keep all monthly
# relative stocks for a stricter comparison of scaled trajectories.
measure <- function(x, dd, k) {
  tr <- matrix(NA_real_, 1L + 12L*p$horizon_years, 3L)
  tr[1, ] <- baseline_counts(life, x)[1:3]
  for (i in 2:nrow(tr)) {
    x <- baseline_step(life, dd, x)
    tr[i, ] <- baseline_counts(life,x)[1:3]
  }
  list(summary = data.frame(N = tr[1,1], K = k, depletion = tr[1,1]/k,
      females = tr[1,2], eggs = tr[1,3], N_27 = tr[i,1], depletion_27 = tr[i,1]/k,
      females_27 = tr[i,2], growth_27 = tr[i,1]/tr[1,1], female_ratio_27 = tr[i,2]/tr[1,2]),
    relative = tr/k)
}
cases <- controls <- list()
for (i in seq_len(nrow(eq))) {
  z <- eq[i, ]
  feedback <- function(k) baseline_feedback(z$curve, z$locus, k, life$r0)
  fractions <- baseline_equilibrium(life, feedback(K0))/K0
  stopifnot(abs(sum(fractions[life$free])-1) < 1e-10)
  for (r in c(.5, 1, 2)) for (active in c(FALSE, TRUE)) {
    ref <- NULL
    for (k in capacity) {
      dd <- if (active) feedback(k) else baseline_feedback("none","none",k,life$r0)
      run <- measure(fractions*r*k, dd, k)
      if (is.null(ref)) ref <- run$relative
      delta <- max(abs(run$relative-ref))
      stopifnot(delta < 1e-10)
      if (active && r == 1) stopifnot(max(abs(sweep(ref,2,ref[1,],"-"))) < 1e-10)
      controls[[length(controls)+1L]] <- data.frame(id = z$id, feedback = active,
        run$summary, max_difference = delta)
    }
  }
  # Retain the old CMR translation only as a numerical comparison.
  # It uses a different age structure and the original survey calendar.
  for (cut in c(NA, cuts)) {
    mapping <- if (is.na(cut)) "all" else "gear"
    fraction <- if (is.na(cut)) 1 else sum(fractions[life$free][ctx$tl >= cut])
    stopifnot(fraction > 0, fraction <= 1)
    for (anchor in anchors) for (k in capacity) {
      n <- anchor/fraction
      run <- measure(fractions*n, feedback(k), k)
      if (mapping == "gear" && cut == L0 && anchor == N0) {
        reference <- old$N[old$mapping == "gear"]
      } else reference <- NA_real_
      cases[[length(cases)+1L]] <- data.frame(id = z$id, mapping, cut, anchor, fraction,
        historical_example = reference, run$summary)
    }
  }
}
z <- do.call(rbind, cases)
u <- do.call(rbind, controls)
stopifnot(nrow(z) == 144L, nrow(u) == 72L,
          max(abs(z$N*z$fraction-z$anchor)) < 1e-8,
          all(u$growth_27[!u$feedback] > 1), all(u$female_ratio_27[!u$feedback] > 1))
# Both the mature and length-selected sets start after the nursery. At
# equilibrium, competition therefore changes both by one common factor.
# Derive the ratio straight from cumulative background survival, without
# using a single equilibrium count.
sex <- ctx$sex
lx <- unlist(lapply(seq_along(life$sex), function(i) {
  s <- life$surv[(i-1L)*life$n + seq_len(life$n)]
  life$sex[i]*c(1,cumprod(head(s, -1)))
}))
stopifnot(all(ctx$age[ctx$tl >= min(cuts)] >= 24L),
          all(ctx$age[life$f][life$mature>0] >= 24L))
for (threshold in cuts) {
  a <- subset(z, mapping == "gear" & cut == threshold)
  ratio <- sum(lx[sex == "F"]*life$mature)/sum(lx[ctx$tl >= threshold])
  stopifnot(nrow(a) == 36L, max(abs(a$females/a$anchor - ratio)) < 1e-12)
}
# Without regulation all starting fractions within a placement share the
# same relative growth. Cohort composition can still differ by placement.
for (i in eq$id) {
  a <- subset(u, id == i & !feedback)
  stopifnot(diff(range(a$growth_27)) < 1e-9, diff(range(a$female_ratio_27)) < 1e-9)
}
print(subset(z, anchor == N0 & K == K0 & (is.na(cut) | cut == L0)), digits = 5)
baseline_table(u, "scale-control", write)
baseline_table(z, "size", write)
