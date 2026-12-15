# Deterministic boundary checks for benign rates. Carry the two reference
# abundance mappings from V1 without fitting outcomes or revising any history.
# From the repository root, use --write to regenerate the results tables.
source("scripts/v1_setup.R")
bundle <- load_skate_parameters()
p <- bundle$params
tau <- as.integer(p$egg_incubation_months)
K <- p$k_harbour_free_swimming
age_row <- subset(bundle$param_table, parameter == "max_age")
caps <- as.integer(c(age_row$plausible_min, p$max_age, age_row$plausible_max))
stopifnot(length(caps) == 3L, tau == p$egg_incubation_months, tau > 0, K > 0)

# Independent of the monthly matrix. Start at hatching and count surviving
# daughters at hatch. A female's hatch-to-daughter delay includes incubation.
cohort <- function(schedule, hatch_survival = schedule$params$H) {
  a <- schedule$female
  x <- schedule$params
  lx <- c(1, cumprod(head(a$p_surv, -1L)))
  attempts <- lx * a$p_mature * x$b * x$female_prob
  daughters <- attempts * x$E * hatch_survival
  years <- a$age_min + tau / 12
  renew <- function(log_lambda) sum(daughters * exp(-log_lambda * years)) - 1
  list(R0 = sum(daughters), yield_star = 1 / sum(attempts),
       lambda = exp(uniroot(renew, c(-1, 1), tol = 1e-13)$root))
}

ref <- build_life_schedule(bundle$rates_table, p)
H_ref <- ref$params$H / cohort(ref)$R0
check_case <- function(cap, mortality, maturity) {
  s <- build_life_schedule(bundle$rates_table, p, max_age = cap,
                           longevity_mode = mortality, maturity_col = maturity)
  x <- s$params
  renewal <- cohort(s)
  m <- build_monthly_life_table(s, tau)
  stopifnot(!x$match_productivity, abs(m$R0 - renewal$R0) < 1e-10,
            abs(m$lambda_annualized - renewal$lambda) < 1e-10,
            abs(renewal$yield_star / x$E - x$H / m$R0) < 1e-10)
  # Hold the reference replacement hatch probability fixed when changing
  # longevity or maturation. Do not retune juvenile survival.
  fixed <- build_monthly_life_table(s, tau, H_override = H_ref)
  stopifnot(abs(fixed$R0 - m$R0 * H_ref / x$H) < 1e-10,
            abs(fixed$lambda_annualized - cohort(s, H_ref)$lambda) < 1e-10)
  # Reproduction begins after the two juvenile years in both maturity schedules.
  nursery <- tau + seq_len(24L)
  stopifnot(any(m$fecundity_f > 0), all(which(m$fecundity_f > 0) > max(nursery) + 1L),
            m$R0 > 1)
  frozen <- function(fertility = 1, nursery_month = 1) {
    surv <- m$survival_f
    surv[nursery] <- surv[nursery] * nursery_month
    lt <- OpenPVA::life_table_metrics(surv, fertility * m$fecundity_f,
                                      timing = "post_breeding", plus_group = FALSE)
    # At stationarity a unit entry cohort reproduces the age vector exactly.
    v <- c(1, cumprod(head(surv, -1L)))
    list(lambda = lt$lambda^12, R0 = lt$R0, residual = max(abs(lt$matrix %*% v - v)))
  }

  # This is a test at fixed N/K = 1. K counts free swimmers of both sexes.
  # The female renewal calculation never substitutes a female count for K.
  for (curve in list(OpenPVA::beverton_holt_multiplier, OpenPVA::ricker_multiplier)) {
    d <- curve(n = K, capacity = K, growth = m$R0)
    stopifnot(abs(d * m$R0 - 1) < 1e-12,
              abs(curve(n = 0, capacity = K, growth = m$R0) - 1) < 1e-12,
              all(curve(n = c(0, K / 2, K, 2 * K), capacity = K, growth = 1) == 1))
    for (test in list(frozen(fertility = d), frozen(nursery_month = d^(1 / 24)))) {
      stopifnot(abs(test$lambda - 1) < 1e-10, abs(test$R0 - 1) < 1e-10,
                test$residual < 1e-10)
    }
    # Deliberately use the annual growth factor. This offsets too little.
    naive <- frozen(fertility = curve(n = K, capacity = K, growth = m$lambda_annualized))
    stopifnot(naive$lambda > 1, abs(naive$R0 - m$R0 / m$lambda_annualized) < 1e-10)
  }

  data.frame(maturity, cap, mortality, R0 = m$R0, lambda_year = m$lambda_annualized,
             hatchlings_per_active_female_star = renewal$yield_star,
             H_star = renewal$yield_star / x$E, lambda_at_fixed_H_ref = fixed$lambda_annualized,
             D_at_K = 1 / m$R0, lambda_at_K_using_yearly_growth = naive$lambda)
}

rows <- list()
for (maturity in c("p_mature", "p_mature_vbgf")) {
  for (cap in caps) {
    modes <- if (cap == p$max_age) "cap_only" else c("cap_only", "m_cy_updated")
    for (mode in modes) rows[[length(rows) + 1L]] <- check_case(cap, mode, maturity)
  }
}
results <- do.call(rbind, rows)
reference <- subset(results, cap == p$max_age & maturity == "p_mature")
stopifnot(nrow(results) == 10L, nrow(reference) == 1L,
          abs(reference$lambda_at_fixed_H_ref - 1) < 1e-10,
          abs(reference$lambda_year - 1.097646) < 1e-6,
          abs(reference$lambda_at_K_using_yearly_growth - 1.083403) < 1e-6)
# Test the abundance translation separately from the replacement calculation.
# The two sizes below are hypothetical fixed density arguments, not forecasts.
anchors <- v1_anchor_diagnostic(v1_context())
stopifnot(isTRUE(all.equal(anchors, read.csv("docs/evidence/v1-audit/background.csv"),
                          tolerance = 1e-10)))
high <- subset(anchors, replacement == 0)
N <- high$n2014_all
scale_factor <- N[2] / N[1]
stopifnot(identical(high$mapping, c("all", "gear")),
          abs(N[1] - p$n0_2014_free_swimming) < 1e-9, N[1] < K, N[2] > K,
          abs(high$q0[1] / high$q0[2] - scale_factor) < 1e-10,
          diff(high$rate_ratio_2025_2014) == 0)

# Are the two central abundance scales compatible with the same N/K inside
# the design range for K? Also distinguish marginal ranges across anchors.
bounds <- function(key) {
  x <- bundle$param_table[bundle$param_table$parameter == key, ]
  stopifnot(nrow(x) == 1L)
  as.numeric(c(x$plausible_min, x$plausible_max))
}
K_range <- bounds("k_harbour_free_swimming")
N_range <- bounds("n0_2014_free_swimming")
support <- data.frame(mapping = high$mapping, min_NK = N / max(K_range),
                      max_NK = N / min(K_range))
support$min_NK_across_anchors <- support$min_NK * min(N_range) / N[1]
support$max_NK_across_anchors <- support$max_NK * max(N_range) / N[1]
stopifnot(scale_factor > max(K_range) / min(K_range),
          support$max_NK[1] < support$min_NK[2],
          support$max_NK_across_anchors[1] > support$min_NK_across_anchors[2])
print(support, digits = 6, row.names = FALSE)
m <- build_monthly_life_table(ref, tau)
curves <- list(Beverton_Holt = OpenPVA::beverton_holt_multiplier,
               Ricker = OpenPVA::ricker_multiplier)
scale_test <- do.call(rbind, lapply(names(curves), function(name) {
  feedback <- curves[[name]]
  D <- feedback(n = N, capacity = K, growth = m$R0)
  ratios <- c(0, N / K, 1, 2)
  stopifnot(max(abs(feedback(K * ratios, K, m$R0) -
                    feedback(scale_factor * K * ratios, scale_factor * K, m$R0))) < 1e-12)
  annual <- vapply(D, function(d) {
    lt <- OpenPVA::life_table_metrics(m$survival_f, d * m$fecundity_f,
                                     timing = "post_breeding", plus_group = FALSE)
    stopifnot(abs(lt$R0 - d * m$R0) < 1e-10)
    lt$lambda^12
  }, numeric(1))
  stopifnot(annual[1] > 1, annual[2] < 1)
  data.frame(curve = name, mapping = high$mapping, N, K, D,
             R0_at_fixed_N = D * m$R0, lambda_at_fixed_N = annual)
}))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--write")) stop("Optional argument: --write")
check_table <- function(table, file) {
  out <- file.path("docs", "evidence", file)
  if (identical(args, "--write")) write.csv(table, out, row.names = FALSE)
  stopifnot(isTRUE(all.equal(read.csv(out), table, tolerance = 1e-10)))
  print(table, digits = 5, row.names = FALSE)
}
check_table(results, "replacement.csv")
check_table(scale_test, "density-scale.csv")
cat("All ten schedules and both scale mappings pass the renewal and matrix checks.\n")
