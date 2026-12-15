#!/usr/bin/env Rscript
# Executable V0 Acceptance Suite (Tests T01-T28) for the Maugean Skate PVA
# Checks the OpenPVA v2.4.0 API and function bodies, analytical benchmarks, all five
# adviser corrections, strict cohort accounting, isolation/observation invariance,
# serial/parallel fixed-seed parity, and lifecycle diagram rendering.

source("scripts/v1_setup.R")
source("R/model_annual.R")
source("R/model_seasonal_native.R")
source("scripts/check_v1.R")

dir.create("outputs/v0", recursive = TRUE, showWarnings = FALSE)
dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)

results <- list()
add_res <- function(row) {
  results[[length(results) + 1L]] <<- row
}

cat("=== Maugean Skate PVA V0 and V1 acceptance suite ===\n")

# ---------------------------------------------------------------------------
# T01: OpenPVA v2.4.0 release commit provenance & data validation
# ---------------------------------------------------------------------------
pkg_ver <- as.character(utils::packageVersion("OpenPVA"))
has_crc <- exists(".check_rate_coverage", envir = asNamespace("OpenPVA"), inherits = FALSE)
pm_formals <- names(formals(OpenPVA::pva_model))
pm_expected <- c(
  "params", "rates", "init", "n_steps", "fields", "globals",
  "name", "dt", "pedigree", "n_loci", "mate_field", "initial_census"
)
bundle <- load_skate_parameters()
signature <- v1_engine_fingerprint()
reference_hash <- "82376fe5803cb85419127a14ad1461c8137ba675fca24f786455b9034fd88465"
t01_ok <- identical(pkg_ver, "2.4.0") && has_crc && identical(pm_formals, pm_expected) &&
  unname(signature["sha256"]) == reference_hash &&
  nrow(bundle$param_table) == 81L && nrow(bundle$rates_table) == 28L
add_res(assert_check(
  "T01", "Engine provenance & data validation", t01_ok,
  sprintf("OpenPVA=%s, crc=%s, params=%d, rates=%d, functions=%s, sha256=%s", pkg_ver, has_crc,
          nrow(bundle$param_table), nrow(bundle$rates_table),signature["count"],signature["sha256"]),
  "OpenPVA=2.4.0 (4ae7f58 API), params=81, rates=28", "exact",
  "Verified v2.4.0 tag API signatures and validate_age_sex_table() across all 12 rate columns"
))

# ---------------------------------------------------------------------------
# T02: Analytical benign, operational & longevity (10/13/17 yr) benchmarks
# ---------------------------------------------------------------------------
sched_benign <- build_life_schedule(bundle$rates_table, max_age = 13L, b = 1.00)
lt_benign <- exact_life_table(sched_benign)

sched_op <- build_life_schedule(bundle$rates_table, max_age = 13L, b = 0.85)
lt_op <- exact_life_table(sched_op)
age5_hatch_op <- sched_op$female$p_mature[6L] * sched_op$params$b * sched_op$params$E * sched_op$params$H

cap10 <- exact_life_table(build_life_schedule(bundle$rates_table, max_age = 10L, longevity_mode = "cap_only"))
cap17 <- exact_life_table(build_life_schedule(bundle$rates_table, max_age = 17L, longevity_mode = "cap_only"))
mcy10 <- exact_life_table(build_life_schedule(bundle$rates_table, max_age = 10L, longevity_mode = "m_cy_updated"))
mcy17 <- exact_life_table(build_life_schedule(bundle$rates_table, max_age = 17L, longevity_mode = "m_cy_updated"))

t02_ok <- abs(lt_benign$R0 - 2.32270) < 1e-4 && abs(lt_benign$lambda - 1.13512) < 1e-4 &&
  abs(lt_op$R0 - 1.97429) < 1e-4 && abs(lt_op$lambda - 1.10685) < 1e-4 &&
  abs(age5_hatch_op - 8.415) < 1e-4 &&
  abs(cap10$lambda - 1.09763) < 5e-4 && abs(cap17$lambda - 1.10935) < 5e-4 &&
  abs(mcy10$lambda - 1.06237) < 5e-4 && abs(mcy17$lambda - 1.13805) < 5e-4

add_res(assert_check(
  "T02", "Benign, operational & longevity benchmarks", t02_ok,
  sprintf("ben=%.5f/%.5f, op=%.5f/%.5f, age5=%.3f, cap=%.4f/%.4f, mcy=%.4f/%.4f",
          lt_benign$R0, lt_benign$lambda, lt_op$R0, lt_op$lambda, age5_hatch_op,
          cap10$lambda, cap17$lambda, mcy10$lambda, mcy17$lambda),
  "ben=2.32270/1.13512, op=1.97429/1.10685, age5=8.415, cap=1.0976/1.1094, mcy=1.0624/1.1381",
  "1e-4 / 5e-4",
  "All analytical matrix metrics match locked benchmarks"
))

# ---------------------------------------------------------------------------
# T03: Grant (2023) historical & corrected collapsed parity
# ---------------------------------------------------------------------------
g_chk <- grant2023_parity_check(bundle$rates_table)
t03_ok <- abs(g_chk$historical$R0 - 1.27444) < 1e-4 &&
  abs(g_chk$historical$lambda - 1.02797) < 1e-4 &&
  abs(g_chk$corrected_collapsed$R0 - 1.86549) < 1e-4 &&
  abs(g_chk$corrected_collapsed$lambda - 1.09857) < 1e-4

add_res(assert_check(
  "T03", "Grant (2023) historical & corrected parity", t03_ok,
  sprintf("hist=%.5f/%.5f, col=%.5f/%.5f",
          g_chk$historical$R0, g_chk$historical$lambda,
          g_chk$corrected_collapsed$R0, g_chk$corrected_collapsed$lambda),
  "hist=1.27444/1.02797, col=1.86549/1.09857", "1e-4",
  "Historical uncapped-s13 RAMAS error and corrected post-breeding schedule reproduced"
))

# ---------------------------------------------------------------------------
# T04: Corrected dual-clock parity (0-month vs 7-month incubation)
# ---------------------------------------------------------------------------
re_0 <- exact_renewal_lambda(sched_op, delay_years = 0)
re_7 <- exact_renewal_lambda(sched_op, delay_years = 7 / 12)
n_clock <- 512L
clock_workers <- v1_workers(commandArgs(trailingOnly = TRUE))
clock_growth <- function(res, steps_per_year) {
  cns <- res$census
  cns <- cns[cns$phase == "interval" & (cns$time + 1L) %% steps_per_year == 0L, ]
  stopifnot(nrow(cns) == 10L*n_clock, all(cns$n_alive > 0))
  estimate_ibm_growth_rate(cns, t_min_years = 2, t_max_years = 10, dt_years = 1/steps_per_year)
}

init_ann <- build_initial_population(3177L, sched_op, age_months_offset = 0L)
m_ann_ben <- build_annual_model(bundle, sched_op, n_steps = 10L, init_pop = init_ann,
                                enable_dispersal = TRUE, enable_survey = FALSE)
res_ann_ben <- OpenPVA::run_scenario(
  OpenPVA::compile_scenario(m_ann_ben, n_runs = n_clock, seed = 101L),
  parallel = clock_workers > 1L, workers = clock_workers
)
g_ann <- clock_growth(res_ann_ben, 1L)

m_sea0 <- build_seasonal_model(bundle, sched_op, n_years = 10L, incubation_months = 0L,
                               laying_mode = "birthday", enable_dispersal = TRUE, enable_survey = FALSE)
res_sea0 <- OpenPVA::run_scenario(
  OpenPVA::compile_scenario(m_sea0, n_runs = n_clock, seed = 102L),
  parallel = clock_workers > 1L, workers = clock_workers
)
g_sea0 <- clock_growth(res_sea0, 12L)

m_sea7 <- build_seasonal_model(bundle, sched_op, n_years = 10L, incubation_months = 7L,
                               laying_mode = "birthday", enable_dispersal = TRUE, enable_survey = FALSE)
res_sea7 <- OpenPVA::run_scenario(
  OpenPVA::compile_scenario(m_sea7, n_runs = n_clock, seed = 103L),
  parallel = clock_workers > 1L, workers = clock_workers
)
g_sea7 <- clock_growth(res_sea7, 12L)

diff_ann_sea0 <- g_ann$mean_r - g_sea0$mean_r
se_diff_0 <- sqrt(g_ann$mcse_r^2 + g_sea0$mcse_r^2)
ci_clock <- unname(t.test(g_ann$per_run_r, g_sea0$per_run_r, conf.level = .95)$conf.int)
utils::write.csv(data.frame(run = seq_len(n_clock), annual = g_ann$per_run_r,
                             monthly0 = g_sea0$per_run_r, monthly7 = g_sea7$per_run_r),
                 "outputs/v0/clock-growth.csv", row.names = FALSE)
t04_ok <- abs(re_0$lambda - 1.10685) < 1e-4 && abs(re_7$lambda - 1.09765) < 1e-4 &&
  abs(re_7$R0 - 1.97429) < 1e-4 &&
  abs(g_ann$mean_r - re_0$r) < 0.002 &&
  abs(g_sea0$mean_r - re_0$r) < 0.002 &&
  all(abs(ci_clock) < 0.002) &&
  abs(g_sea7$mean_r - re_7$r) < 0.002 &&
  (g_sea7$mean_r < g_ann$mean_r - 0.004)

add_res(assert_check(
  "T04", "Corrected dual-clock parity (0-mo & 7-mo)", t04_ok,
  sprintf("ann=%.5f (+-%.5f), sea0=%.5f (+-%.5f), diff=%.5f (+-%.5f), 95%% CI [%.5f, %.5f], sea7=%.5f (+-%.5f vs %.5f)",
          g_ann$mean_r, g_ann$mcse_r, g_sea0$mean_r, g_sea0$mcse_r,
          diff_ann_sea0, se_diff_0, ci_clock[1], ci_clock[2], g_sea7$mean_r, g_sea7$mcse_r, re_7$r),
  sprintf("ann/sea0=%.5f, sea7=%.5f (lam=1.09765, R0=1.97429)", re_0$r, re_7$r),
  "Annual-minus-zero-delay 95% MC interval inside +/-0.002",
  "512 runs per clock. Aligned November censuses from years 2 through 10"
))

# ---------------------------------------------------------------------------
# T05: Stationary gravity dispersal (55/25/20, zone departures, semigroup & IBM)
# ---------------------------------------------------------------------------
pi_mh <- c(MH_TableHead = 0.55, MH_SwanBasin = 0.25, MH_WHA = 0.20)
p1_mh <- build_gravity_dispersal(pi_mh, mean_departure = 0.10, dt = 1, include_bathurst = FALSE)
p05_mh <- build_gravity_dispersal(pi_mh, mean_departure = 0.10, dt = 0.5, include_bathurst = FALSE)
pm_mh <- build_gravity_dispersal(pi_mh, mean_departure = 0.10, dt = 1 / 12, include_bathurst = FALSE)
d_zone <- 1 - diag(p1_mh)
mean_dep <- sum(pi_mh * d_zone)
pm_12 <- diag(3)
for (k in 1:12) pm_12 <- pm_12 %*% pm_mh

final_ann <- res_ann_ben$census[res_ann_ben$census$phase == "interval" & res_ann_ben$census$time == 9L, ]
shares_ann <- colMeans(cbind(
  final_ann$n_tablehead / final_ann$n_alive,
  final_ann$n_swanbasin / final_ann$n_alive,
  final_ann$n_wha / final_ann$n_alive
))
final_sea <- res_sea7$census[res_sea7$census$phase == "interval" & res_sea7$census$time == 119L, ]
shares_sea <- colMeans(cbind(
  final_sea$n_tablehead / final_sea$n_alive,
  final_sea$n_swanbasin / final_sea$n_alive,
  final_sea$n_wha / final_sea$n_alive
))

t05_ok <- max(abs(drop(pi_mh %*% p1_mh) - pi_mh)) < 1e-12 &&
  max(abs(drop(pi_mh %*% p05_mh) - pi_mh)) < 1e-12 &&
  max(abs((p05_mh %*% p05_mh) - p1_mh)) < 1e-12 &&
  max(abs(pm_12 - p1_mh)) < 1e-11 &&
  abs(mean_dep - 0.10) < 1e-12 &&
  max(abs(shares_ann - unname(pi_mh))) < 0.015 &&
  max(abs(shares_sea - unname(pi_mh))) < 0.015

add_res(assert_check(
  "T05", "Stationary gravity dispersal & semigroup", t05_ok,
  sprintf("d_zone=(%.4f,%.4f,%.4f), ann=(%.3f,%.3f,%.3f), sea=(%.3f,%.3f,%.3f)",
          d_zone[1], d_zone[2], d_zone[3],
          shares_ann[1], shares_ann[2], shares_ann[3],
          shares_sea[1], shares_sea[2], shares_sea[3]),
  "pi=(0.550,0.250,0.200), mean_d=0.10, P0.5^2=P1, P_{1/12}^12=P1", "< 0.015 IBM / 1e-11 matrix",
  "Zone-specific detailed-balance departures preserve 55/25/20 in both clocks with zero WHA drift"
))

# ---------------------------------------------------------------------------
# T06: Matched-productivity archetypes A / B / C
# ---------------------------------------------------------------------------
arch_names <- c("A", "B", "C")
arch_lt <- list()
arch_ibm <- list()
for (a in arch_names) {
  sc_a <- build_life_schedule(bundle$rates_table, archetype = a)
  arch_lt[[a]] <- exact_life_table(sc_a)
  ip_a <- build_initial_population(3177L, sc_a)
  m_a <- build_annual_model(bundle, sc_a, n_steps = 12L, init_pop = ip_a,
                            enable_dispersal = FALSE, enable_survey = FALSE, name = paste0("arch_", a))
  r_a <- OpenPVA::run_scenario(
    OpenPVA::compile_scenario(m_a, n_runs = 60L, seed = 200L + match(a, arch_names)),
    parallel = TRUE, workers = 2L
  )
  arch_ibm[[a]] <- estimate_ibm_growth_rate(r_a$census, t_min_years = 2, t_max_years = 12, dt_years = 1)
}
t06_ok <- all(vapply(arch_lt, function(x) {
  abs(x$C - 0.94273) < 1e-4 && abs(x$R0 - 1.97429) < 1e-4 && abs(x$lambda - 1.10685) < 1e-4
}, logical(1))) &&
  all(vapply(arch_ibm, function(g) abs(g$mean_r - lt_op$r) < 0.003 && abs(g$mean_r - lt_op$r) < 3 * g$mcse_r, logical(1)))

add_res(assert_check(
  "T06", "Matched-productivity archetypes A/B/C", t06_ok,
  sprintf("C_C=%.5f, IBM r=(%.5f, %.5f, %.5f)",
          arch_lt$C$C, arch_ibm$A$mean_r, arch_ibm$B$mean_r, arch_ibm$C$mean_r),
  "C=0.94273, R0=1.97429, lam=1.10685, r=0.10152", "< 1e-4 det / < 0.003 IBM",
  sprintf("Exact Archetype C J=%.6f produces identical R0, lambda, and IBM r",
          build_life_schedule(bundle$rates_table, archetype = "C")$params$J)
))

# ---------------------------------------------------------------------------
# T07: Alternative juvenile mortality allocation eliminating Astra's reversal
# ---------------------------------------------------------------------------
run_intervention_contrast <- function(sched_base, label, seed_base) {
  # Evaluate 4-year expected age-4 female recruits from 100 mature females at H=0.400
  # contrasting +1.8 pp egg survival (H=0.418) vs 40 age-1 releases (20 F * 0.70 * S1*S2*S3)
  s_f <- sched_base$female$p_surv
  det_egg <- 100 * 0.85 * sched_base$params$E * 0.018 * 0.5 * prod(s_f[1:4])
  det_rel <- 20 * 0.70 * prod(s_f[2:4])

  # IBM paired verification (1,500 fast single-pulse replicates starting with 142 mature females so
  # E[reproducing females at t=0 after S8=0.702635] = 99.8 ~ 100 reproducing females)
  n_init_f <- 142L
  init_dams <- OpenPVA::pva_population(
    sex = rep("F", n_init_f), age = rep(8L, n_init_f), age_months = rep(96L, n_init_f),
    patch_id = rep("MH_TableHead", n_init_f), mature = rep(TRUE, n_init_f),
    released_new = rep(FALSE, n_init_f), wildborn = rep(TRUE, n_init_f)
  )
  # Base (H = 0.400)
  m0 <- build_annual_model(bundle, sched_base, n_steps = 5L, init_pop = init_dams,
                           enable_dispersal = FALSE, enable_survey = FALSE, repro_single_pulse = TRUE,
                           overrides = list(egg_hatch_surv_benign = 0.400))
  # Egg boost (H = 0.418)
  m_egg <- build_annual_model(bundle, sched_base, n_steps = 5L, init_pop = init_dams,
                              enable_dispersal = FALSE, enable_survey = FALSE, repro_single_pulse = TRUE,
                              overrides = list(egg_hatch_surv_benign = 0.418))
  # 40 age-1 releases at t=0 (1-yr pulse -> age 4 at time 3 after 3 steps)
  m_rel <- build_annual_model(bundle, sched_base, n_steps = 4L, init_pop = init_dams,
                              enable_dispersal = FALSE, enable_release = TRUE, enable_survey = FALSE,
                              repro_single_pulse = TRUE,
                              captive_release_annual_n = 40L, release_n_years = 1L,
                              overrides = list(egg_hatch_surv_benign = 0.400))

  r0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m0, n_runs = 1500L, seed = seed_base), parallel = TRUE, workers = 2L)
  re <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_egg, n_runs = 1500L, seed = seed_base), parallel = TRUE, workers = 2L)
  rr <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_rel, n_runs = 1500L, seed = seed_base), parallel = TRUE, workers = 2L)

  # Wild YOY cohort from t=0 reaches age 4 at interval census time = 4
  d_egg_ibm <- re$census$n_age4_f[re$census$phase == "interval" & re$census$time == 4L] -
    r0$census$n_age4_f[r0$census$phase == "interval" & r0$census$time == 4L]
  # Released age-1 juveniles at t=0 reach age 4 at interval census time = 3
  d_rel_ibm <- rr$census$n_age4_f[rr$census$phase == "interval" & rr$census$time == 3L] -
    r0$census$n_age4_f[r0$census$phase == "interval" & r0$census$time == 3L]

  list(
    label = label,
    det_egg = det_egg, det_rel = det_rel,
    ibm_egg = mean(d_egg_ibm), mcse_egg = stats::sd(d_egg_ibm) / sqrt(length(d_egg_ibm)),
    ibm_rel = mean(d_rel_ibm), mcse_rel = stats::sd(d_rel_ibm) / sqrt(length(d_rel_ibm)),
    S1_S3 = prod(s_f[2:4])
  )
}

sc_e45_prop <- build_life_schedule(bundle$rates_table, archetype = "astra_E45", juv_alloc = "proportional_0_3")
sc_e45_neo  <- build_life_schedule(bundle$rates_table, archetype = "astra_E45", juv_alloc = "age0_neonate")
sc_c_prop   <- build_life_schedule(bundle$rates_table, archetype = "C", juv_alloc = "proportional_0_3")
sc_c_neo    <- build_life_schedule(bundle$rates_table, archetype = "C", juv_alloc = "age0_neonate")

c_ref      <- run_intervention_contrast(sched_op, "Reference (E=24)", 301L)
c_e45_prop <- run_intervention_contrast(sc_e45_prop, "E45 proportional 0..3", 302L)
c_e45_neo  <- run_intervention_contrast(sc_e45_neo,  "E45 age0 neonate", 303L)
c_c_prop   <- run_intervention_contrast(sc_c_prop,   "Arch C proportional 0..3", 304L)
c_c_neo    <- run_intervention_contrast(sc_c_neo,    "Arch C age0 neonate", 305L)

# Exact analytical break-even egg improvement delta_H*
dh_ref      <- 100 * breakeven_egg_improvement(sched_op$params$E, sched_op$female$p_surv[1L])
dh_e45_prop <- 100 * breakeven_egg_improvement(sc_e45_prop$params$E, sc_e45_prop$female$p_surv[1L])
dh_e45_neo  <- 100 * breakeven_egg_improvement(sc_e45_neo$params$E, sc_e45_neo$female$p_surv[1L])
dh_c_prop   <- 100 * breakeven_egg_improvement(sc_c_prop$params$E, sc_c_prop$female$p_surv[1L])
dh_c_neo    <- 100 * breakeven_egg_improvement(sc_c_neo$params$E, sc_c_neo$female$p_surv[1L])

dh_ok <- abs(dh_ref - 2.285) < 0.01 && abs(dh_e45_prop - 1.458) < 0.01 &&
  abs(dh_e45_neo - 2.285) < 0.01 && abs(dh_c_prop - 1.121) < 0.01 &&
  abs(dh_c_neo - 1.869) < 0.01

t07_ok <- dh_ok && abs(c_ref$det_egg - 3.0853) < 1e-3 && abs(c_ref$det_rel - 3.9163) < 1e-3 &&
  c_e45_prop$det_egg > c_e45_prop$det_rel && abs(c_e45_prop$det_rel - 2.500) < 0.02 &&
  c_e45_neo$det_rel > c_e45_neo$det_egg && abs(c_e45_neo$det_rel - 3.9163) < 1e-3 &&
  c_c_prop$det_egg > c_c_prop$det_rel &&
  c_c_neo$det_rel > c_c_neo$det_egg && abs(c_c_neo$det_rel - 3.9163) < 1e-3 &&
  (c_e45_prop$ibm_egg > c_e45_prop$ibm_rel) &&
  (c_e45_neo$ibm_rel > c_e45_neo$ibm_egg) &&
  abs(c_e45_neo$ibm_rel - c_e45_neo$det_rel) < 3 * max(0.05, c_e45_neo$mcse_rel) &&
  abs((c_c_neo$ibm_egg - c_c_neo$ibm_rel) - (c_c_neo$det_egg - c_c_neo$det_rel)) <
    3 * sqrt(c_c_neo$mcse_egg^2 + c_c_neo$mcse_rel^2)

add_res(assert_check(
  "T07", "Juvenile mortality timing & break-even delta_H*", t07_ok,
  sprintf("dH*=(%.3f,%.3f,%.3f,%.3f,%.3f pp); prop_E45 %.2f>%.2f; neo_E45 %.2f>%.2f; ArchC_neo IBM diff %.2f (unresolved)",
          dh_ref, dh_e45_prop, dh_e45_neo, dh_c_prop, dh_c_neo,
          c_e45_prop$ibm_egg, c_e45_prop$ibm_rel, c_e45_neo$ibm_rel, c_e45_neo$ibm_egg,
          c_c_neo$ibm_egg - c_c_neo$ibm_rel),
  "dH*=(2.285,1.458,2.285,1.121,1.869 pp); E45 flips; ArchC_neo analytical +0.145 & IBM unresolved",
  "Exact rank flip + <3*MCSE",
  "Exact break-even thresholds reproduced; Arch C neo IBM contrast flagged unresolved within 95% MC CI"
))

# ---------------------------------------------------------------------------
# T08: Conditional competing-risks catastrophe mortality
# ---------------------------------------------------------------------------
p_cat_11_25 <- competing_risks_catastrophe(1 - 11 / 25)
p_cat_14_25 <- competing_risks_catastrophe(1 - 14 / 25)
p_cat_11_18 <- competing_risks_catastrophe(1 - 11 / 18)
p_egg_max <- stage_catastrophe_mortality(p_cat_11_18, 3.0)

# Controlled cohort: 2000 adults (age 8) + 2000 juveniles (age 2) surviving 1 forced catastrophe year
n_cohort <- 2000L
init_cat <- OpenPVA::pva_population(
  sex = rep("F", 2L * n_cohort),
  age = c(rep(8L, n_cohort), rep(2L, n_cohort)),
  age_months = c(rep(96L, n_cohort), rep(24L, n_cohort)),
  patch_id = rep("MH_TableHead", 2L * n_cohort),
  mature = c(rep(TRUE, n_cohort), rep(FALSE, n_cohort)),
  released_new = rep(FALSE, 2L * n_cohort),
  wildborn = rep(TRUE, 2L * n_cohort)
)
m_cat <- build_annual_model(
  bundle, sched_op, n_steps = 1L, init_pop = init_cat,
  enable_catastrophe = TRUE, enable_dispersal = FALSE, enable_survey = FALSE,
  catastrophe_annual_prob = 1.0, catastrophe_adult_mort = p_cat_11_25
)
res_cat <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_cat, n_runs = 60L, seed = 401L))
c1 <- res_cat$census[res_cat$census$phase == "interval" & res_cat$census$time == 0L, ]
# Survived adults: mature (no immature at age 2 -> age 3 becomes mature with p_mature[4]=0!)
realized_s_adult <- mean(c1$n_mature_f) / n_cohort
exp_s_adult <- sched_op$female$p_surv[9L] * (1 - p_cat_11_25)
realized_s_juv <- mean(c1$n_alive - c1$n_mature_f - c1$n_age0) / n_cohort
exp_s_juv <- sched_op$female$p_surv[3L] * (1 - p_cat_11_25)^bundle$params$catastrophe_juv_mort_mult
realized_yoy_per_surv_dam <- mean(c1$n_age0 / c1$n_mature_f)
exp_yoy_per_surv_dam <- sched_op$params$b * sched_op$params$E * sched_op$params$H *
  (1 - p_cat_11_25)^bundle$params$catastrophe_egg_mort_mult

mcse_adult <- sqrt(exp_s_adult * (1 - exp_s_adult) / (60 * n_cohort))
mcse_juv <- sqrt(exp_s_juv * (1 - exp_s_juv) / (60 * n_cohort))

t08_ok <- abs(p_cat_11_25 - 0.20783) < 1e-4 &&
  abs(p_cat_14_25 - 0.37758) < 1e-4 &&
  abs(p_cat_11_18 - 0.44988) < 1e-4 &&
  p_egg_max < 1 &&
  abs(0.695^(348 / 365) * (1 - p_cat_11_25) - 0.56) < 1e-6 &&
  abs(realized_s_adult - exp_s_adult) < max(0.005, 4 * mcse_adult) &&
  abs(realized_s_juv - exp_s_juv) < max(0.005, 4 * mcse_juv) &&
  abs(realized_yoy_per_surv_dam - exp_yoy_per_surv_dam) < 0.25

add_res(assert_check(
  "T08", "Conditional competing-risks catastrophes", t08_ok,
  sprintf("p_ex=(%.4f,%.4f,%.4f), S_ad=%.4f (exp %.4f), S_juv=%.4f (exp %.4f), yoy/dam=%.2f (exp %.2f)",
          p_cat_11_25, p_cat_14_25, p_cat_11_18,
          realized_s_adult, exp_s_adult, realized_s_juv, exp_s_juv,
          realized_yoy_per_surv_dam, exp_yoy_per_surv_dam),
  "p_ex=(0.2078,0.3776,0.4499), S_ad*S_cat & hazard scaling exact", "< 4*MCSE",
  "Competing-risks excess mortality combines with baseline survival without subtraction bias or >1 overflow"
))

# ---------------------------------------------------------------------------
# T09: Capsule incubation timing (< 7 mo zero hatch) & maternal independence
# ---------------------------------------------------------------------------
init_dams <- OpenPVA::pva_population(
  sex = rep("F", 500L), age = rep(6L, 500L), age_months = rep(83L, 500L),
  patch_id = rep("MH_TableHead", 500L), mature = rep(TRUE, 500L),
  released_new = rep(FALSE, 500L), wildborn = rep(TRUE, 500L)
)
# Dams start at age_months=83; at step 0, age_mature -> 84 -> lay eggs at step 0;
# Capsules incubate steps 1..7 and hatch at step 7!
sched_b1 <- build_life_schedule(bundle$rates_table, b = 1.0)
m_cap_intact <- build_seasonal_model(bundle, sched_b1, n_years = 1L, init_pop = init_dams,
                                     incubation_months = 7L, laying_mode = "birthday",
                                     enable_dispersal = FALSE, enable_survey = FALSE)
m_cap_nodam  <- build_seasonal_model(bundle, sched_b1, n_years = 1L, init_pop = init_dams,
                                     incubation_months = 7L, laying_mode = "birthday",
                                     enable_dispersal = FALSE, enable_survey = FALSE,
                                     dam_removal_month = 0L)

res_intact <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_cap_intact, n_runs = 30L, seed = 501L))
res_nodam  <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_cap_nodam, n_runs = 30L, seed = 501L))

early_hatch_intact <- sum(res_intact$census$n_age0[res_intact$census$phase == "interval" & res_intact$census$time %in% 0:6])
early_hatch_nodam  <- sum(res_nodam$census$n_age0[res_nodam$census$phase == "interval" & res_nodam$census$time %in% 0:6])
h7_intact <- res_intact$census$n_age0[res_intact$census$phase == "interval" & res_intact$census$time == 7L]
h7_nodam  <- res_nodam$census$n_age0[res_nodam$census$phase == "interval" & res_nodam$census$time == 7L]
h8_nodam  <- res_nodam$census$n_age0[res_nodam$census$phase == "interval" & res_nodam$census$time == 8L]
# Expected surviving dams after 1 monthly step -> laid eggs -> 0.55 hatch
s_dam_1mo <- sched_b1$female$p_surv[7L]^(1 / 12)
exp_h7 <- 500 * s_dam_1mo * 24 * 0.55
# Post-hatch month-8 survival vs S_0^(1/12)
realized_post_hatch <- mean(h8_nodam / h7_nodam)
exp_post_hatch <- sched_b1$female$p_surv[1L]^(1 / 12)
dams_after_rem <- max(res_nodam$census$n_mature_f[res_nodam$census$phase == "interval" & res_nodam$census$time >= 1L])

t09_ok <- early_hatch_intact == 0 && early_hatch_nodam == 0 &&
  dams_after_rem == 0 &&
  abs(mean(h7_intact) - exp_h7) < 150 &&
  abs(mean(h7_nodam) - mean(h7_intact)) < 150 &&
  abs(realized_post_hatch - exp_post_hatch) < 0.005

add_res(assert_check(
  "T09", "Capsule timing & maternal independence", t09_ok,
  sprintf("early=%d/%d, dams_t>=1=%d, h7_intact=%.1f, h7_nodam=%.1f (exp %.1f), post_1mo=%.4f (exp %.4f)",
          early_hatch_intact, early_hatch_nodam, dams_after_rem,
          mean(h7_intact), mean(h7_nodam), exp_h7, realized_post_hatch, exp_post_hatch),
  "0 hatch <7mo, consistent mean hatch without dams, post-hatch S0^(1/12)", "< 150 eggs / 0.005 S",
  "Eggs never hatch before 7 months and survive independently after 100% dam removal"
))

# ---------------------------------------------------------------------------
# T10: Strict cohort accounting across both clocks (with active cat + disp + rel)
# ---------------------------------------------------------------------------
m_ann_full <- build_annual_model(bundle, sched_op, n_steps = 6L,
                                 enable_catastrophe = TRUE, enable_dispersal = TRUE,
                                 enable_release = TRUE, enable_survey = TRUE,
                                 captive_release_annual_n = 40L, release_n_years = 3L,
                                 catastrophe_adult_mort = p_cat_11_25)
res_ann_full <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_ann_full, n_runs = 5L, seed = 601L))
acc_ann <- OpenPVA::summarise_accounting(res_ann_full)

m_sea_full <- build_seasonal_model(bundle, sched_op, n_years = 3L, incubation_months = 7L,
                                   enable_catastrophe = TRUE, enable_dispersal = TRUE,
                                   enable_survey = TRUE)
res_sea_full <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_sea_full, n_runs = 5L, seed = 602L))
acc_sea <- OpenPVA::summarise_accounting(res_sea_full)

t10_ok <- all(acc_ann$reconciled) && all(acc_ann$residual == 0) &&
  all(acc_sea$reconciled) && all(acc_sea$residual == 0)

add_res(assert_check(
  "T10", "Strict cohort accounting reconciliation", t10_ok,
  sprintf("ann_rows=%d (reconciled=%s, max_res=%d), sea_rows=%d (reconciled=%s, max_res=%d)",
          nrow(acc_ann), all(acc_ann$reconciled), max(abs(acc_ann$residual)),
          nrow(acc_sea), all(acc_sea$reconciled), max(abs(acc_sea$residual))),
  "100% reconciled, residual == 0", "exact",
  "Every interval across annual and seasonal active models reconciles with zero residual"
))

# ---------------------------------------------------------------------------
# T11: Bathurst isolation & strict observation independence
# ---------------------------------------------------------------------------
max_bh <- max(c(res_ann_full$census$n_bathurst, res_sea_full$census$n_bathurst))
sc_obs_a <- OpenPVA::compile_scenario(
  build_annual_model(bundle, sched_op, n_steps = 5L, enable_survey = TRUE, survey_q = 0.05),
  n_runs = 5L, seed = 701L
)
sc_obs_b <- OpenPVA::compile_scenario(
  build_annual_model(bundle, sched_op, n_steps = 5L, enable_survey = TRUE, survey_q = 0.45,
                     overrides = list(cpue_selectivity_l50_mm = 400)),
  n_runs = 5L, seed = 701L
)
res_obs_a <- OpenPVA::run_scenario(sc_obs_a)
res_obs_b <- OpenPVA::run_scenario(sc_obs_b)
surv_a <- sum(res_obs_a$events$value[res_obs_a$events$event_type == "survey_detection"])
surv_b <- sum(res_obs_b$events$value[res_obs_b$events$event_type == "survey_detection"])

t11_ok <- (max_bh == 0L) && identical(res_obs_a$census, res_obs_b$census) && (surv_b > surv_a)

add_res(assert_check(
  "T11", "Bathurst isolation & observation independence", t11_ok,
  sprintf("max_Bathurst=%d, latent_identical=%s, detections=(%d vs %d)",
          max_bh, identical(res_obs_a$census, res_obs_b$census), surv_a, surv_b),
  "max_Bathurst=0, census identical, detections differ", "bit-identical",
  "Zero natural Bathurst colonisation and zero survey contamination of latent RNG/state"
))

# ---------------------------------------------------------------------------
# T12: Null-action zero CRN diff, serial/parallel seed parity & lifecycle plots
# ---------------------------------------------------------------------------
sc_null_a <- OpenPVA::compile_scenario(m_ann_full, overrides = list(enable_release = FALSE),
                                       n_runs = 5L, seed = 801L)
sc_null_b <- OpenPVA::compile_scenario(m_ann_full, overrides = list(captive_release_annual_n = 0L, enable_release = TRUE),
                                       n_runs = 5L, seed = 801L)
res_na <- OpenPVA::run_scenario(sc_null_a)
res_nb <- OpenPVA::run_scenario(sc_null_b)
null_diff_zero <- identical(res_na$census, res_nb$census)

res_ann_ser <- OpenPVA::run_scenario(sc_obs_a, parallel = FALSE)
res_ann_par <- OpenPVA::run_scenario(sc_obs_a, parallel = TRUE, workers = 2L)
sc_sea_par_spec <- OpenPVA::compile_scenario(m_sea_full, n_runs = 4L, seed = 802L)
res_sea_ser <- OpenPVA::run_scenario(sc_sea_par_spec, parallel = FALSE)
res_sea_par <- OpenPVA::run_scenario(sc_sea_par_spec, parallel = TRUE, workers = 2L)

par_ann_ok <- identical(res_ann_ser$census, res_ann_par$census) &&
  identical(res_ann_ser$accounting, res_ann_par$accounting)
par_sea_ok <- identical(res_sea_ser$census, res_sea_par$census) &&
  identical(res_sea_ser$accounting, res_sea_par$accounting)

# Render lifecycle diagrams from OpenPVA::plot.pva_model()
grDevices::png("docs/figures/lifecycle-annual.png", width = 2100, height = 1050, res = 150)
graphics::plot(m_ann_full, main = "Maugean Skate Annual Benchmark Lifecycle (dt = 1 yr)")
grDevices::dev.off()

grDevices::png("docs/figures/lifecycle-seasonal.png", width = 2100, height = 1050, res = 150)
graphics::plot(m_sea_full, main = "Maugean Skate Seasonal Capsule Lifecycle (dt = 1/12 yr)")
grDevices::dev.off()

plots_ok <- file.exists("docs/figures/lifecycle-annual.png") &&
  file.info("docs/figures/lifecycle-annual.png")$size > 10000 &&
  file.exists("docs/figures/lifecycle-seasonal.png") &&
  file.info("docs/figures/lifecycle-seasonal.png")$size > 10000

t12_ok <- null_diff_zero && par_ann_ok && par_sea_ok && plots_ok

add_res(assert_check(
  "T12", "Null-action CRN, serial/parallel parity & plots", t12_ok,
  sprintf("null_diff=%s, par_ann=%s, par_sea=%s, plots=%s",
          null_diff_zero, par_ann_ok, par_sea_ok, plots_ok),
  "all TRUE", "bit-identical",
  "Null intervention gives zero CRN delta, workers=1 vs 2 bit-identical, lifecycle PNGs rendered"
))

# ---------------------------------------------------------------------------
# T13: Parameter propagation & zero silent J compensation (V0.1 Fix #1)
# ---------------------------------------------------------------------------
init_p_ann <- build_initial_population(800L, sched_op)
m_p_base_ann <- build_annual_model(bundle, n_steps = 4L, init_pop = init_p_ann, enable_survey = TRUE)
r_p_base_ann <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_p_base_ann, n_runs = 8L, seed = 901L))

# Individual perturbations in bundle$params (NOT pre-built schedule!)
pert_checks <- logical()

# 1. Increasing H 0.550 -> 0.568 without match_productivity keeps J identical and raises lambda
b_h <- bundle; b_h$params$egg_hatch_surv_benign <- 0.568
sc_h <- build_life_schedule(b_h$rates_table, params = b_h$params, match_productivity = FALSE)
lt_h <- exact_life_table(sc_h)
pert_checks["no_silent_j_comp"] <- abs(sc_h$params$J - sched_op$params$J) < 1e-12 &&
  lt_h$lambda > lt_op$lambda + 0.002

# 2. Annual perturbations: E=45, H=0.40, b=0.60, disp_mh_annual=0, max_age=10, female_prob=0.65
run_ann_p <- function(mod_list, seed = 901L) {
  b_mod <- bundle
  for (nm in names(mod_list)) b_mod$params[[nm]] <- mod_list[[nm]]
  m <- build_annual_model(b_mod, n_steps = 4L, init_pop = init_p_ann, enable_survey = TRUE)
  OpenPVA::run_scenario(OpenPVA::compile_scenario(m, n_runs = 8L, seed = seed))
}
r_ann_e45 <- run_ann_p(list(wild_eggs_per_mature_female = 45.0))
r_ann_h40 <- run_ann_p(list(egg_hatch_surv_benign = 0.40))
r_ann_b60 <- run_ann_p(list(breeding_prob_baseline = 0.60))
r_ann_f65 <- run_ann_p(list(offspring_female_prob = 0.65))
r_ann_a10 <- run_ann_p(list(max_age = 10L))
r_ann_d0  <- run_ann_p(list(disp_mh_annual = 0.0))

n_disp_d0 <- sum(r_ann_d0$events$value[r_ann_d0$events$event_type == "dispersal"])
n_cross_d0 <- sum(r_ann_d0$events$value[
  r_ann_d0$events$event_type == "patch_transition" &
    r_ann_d0$events$origin_patch_id != r_ann_d0$events$destination_patch_id
])
pert_checks["ann_E45"] <- mean(r_ann_e45$census$n_age0[r_ann_e45$census$time == 3L]) >
  1.3 * mean(r_p_base_ann$census$n_age0[r_p_base_ann$census$time == 3L])
pert_checks["ann_H40"] <- mean(r_ann_h40$census$n_age0[r_ann_h40$census$time == 3L]) <
  0.85 * mean(r_p_base_ann$census$n_age0[r_p_base_ann$census$time == 3L])
pert_checks["ann_b60"] <- mean(r_ann_b60$census$n_age0[r_ann_b60$census$time == 3L]) <
  0.85 * mean(r_p_base_ann$census$n_age0[r_p_base_ann$census$time == 3L])
pert_checks["ann_f65"] <- mean(r_ann_f65$census$n_female[r_ann_f65$census$time == 3L]) >
  mean(r_p_base_ann$census$n_female[r_p_base_ann$census$time == 3L])
pert_checks["ann_maxage10"] <- mean(r_ann_a10$census$n_alive[r_ann_a10$census$time == 3L]) <
  mean(r_p_base_ann$census$n_alive[r_p_base_ann$census$time == 3L])
pert_checks["ann_disp0"] <- (n_disp_d0 == 0 && n_cross_d0 == 0)

# 3. Seasonal perturbations through bundle$params (holding init fixed to isolate E/H/b,
# plus verifying disp=0 -> 0 cross-zone moves and n0 override -> N0 shifts dynamically)
st_sea_p <- build_seasonal_initial_state(600L, sched_op, incubation_months = 7L)
m_p_base_sea <- build_seasonal_model(bundle, n_years = 2L, enable_survey = FALSE,
                                     init_pop = st_sea_p$population, init_capsules = st_sea_p$capsules)
r_sea_b0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_p_base_sea, n_runs = 6L, seed = 902L))
run_sea_p <- function(mod_list, fixed_init = TRUE) {
  b_mod <- bundle
  for (nm in names(mod_list)) b_mod$params[[nm]] <- mod_list[[nm]]
  m <- if (fixed_init) {
    build_seasonal_model(b_mod, n_years = 2L, enable_survey = FALSE,
                         init_pop = st_sea_p$population, init_capsules = st_sea_p$capsules)
  } else {
    build_seasonal_model(b_mod, n_years = 1L, enable_survey = FALSE)
  }
  OpenPVA::run_scenario(OpenPVA::compile_scenario(m, n_runs = 6L, seed = 902L))
}
r_sea_e45 <- run_sea_p(list(wild_eggs_per_mature_female = 45.0))
r_sea_h40 <- run_sea_p(list(egg_hatch_surv_benign = 0.40))
r_sea_b60 <- run_sea_p(list(breeding_prob_baseline = 0.60))
r_sea_d0  <- run_sea_p(list(disp_mh_annual = 0.0, n0_2014_free_swimming = 450L), fixed_init = FALSE)
n_disp_sea_d0 <- sum(r_sea_d0$events$value[r_sea_d0$events$event_type == "dispersal"])

pert_checks["sea_E45"] <- max(r_sea_e45$census$n_capsules) > 1.3 * max(r_sea_b0$census$n_capsules)
pert_checks["sea_H40"] <- mean(r_sea_h40$census$n_age0[r_sea_h40$census$phase == "interval" & r_sea_h40$census$time == 23L]) <
  0.85 * mean(r_sea_b0$census$n_age0[r_sea_b0$census$phase == "interval" & r_sea_b0$census$time == 23L])
pert_checks["sea_b60"] <- max(r_sea_b60$census$n_capsules) < 0.85 * max(r_sea_b0$census$n_capsules)
pert_checks["sea_disp0_and_n0"] <- (n_disp_sea_d0 == 0) &&
  (r_sea_d0$census$n_alive[r_sea_d0$census$phase == "initial"][1L] == 450L)

t13_ok <- all(pert_checks)
add_res(assert_check(
  "T13", "Parameter binding & zero silent J compensation", t13_ok,
  sprintf("%d/%d checks true; J_at_H568=%.6f, lam_at_H568=%.5f, disp0_moves=(%d,%d)",
          sum(pert_checks), length(pert_checks), sc_h$params$J, lt_h$lambda, n_disp_d0, n_disp_sea_d0),
  "11/11 directionally valid + J preserved + 0 dispersal moves at disp=0", "exact",
  "E/H/b/disp/max_age/female_prob/n0 propagate cleanly from bundle$params & overrides without compensating J"
))

# ---------------------------------------------------------------------------
# T14: Capsule conservation & incubation-wide catastrophe exposure (V0.1 Fix #2)
# ---------------------------------------------------------------------------
cap_acc_ok <- verify_capsule_accounting(res_sea_full)
m_drop <- build_seasonal_model(bundle, sched_op, n_years = 1L, incubation_months = 7L,
                               enable_dispersal = FALSE, enable_survey = FALSE,
                               debug_drop_n = 200L, debug_drop_time = 3L,
                               overrides = list(n0_2014_free_swimming = 1200L))
r_drop <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_drop, n_runs = 1L, seed = 903L))
cap_acc_drop <- verify_capsule_accounting(r_drop)
drop_caught <- any(!cap_acc_drop$reconciled) && any(cap_acc_drop$res_hatch == -200)

# Forced catastrophe across 100 newly laid (elapsed=0) and 100 3-month-old (elapsed=3) capsules
caps_mix <- list(
  dam_id = seq_len(200L),
  patch_id = rep("MH_TableHead", 200L),
  depth_stratum = rep(">15m", 200L),
  elapsed_months = c(rep(0L, 100L), rep(3L, 100L)),
  lay_time = c(rep(-1L, 100L), rep(-4L, 100L))
)
init_empty_f <- OpenPVA::pva_population(
  sex = "F", age = 2L, age_months = 25L, tl_mm = 398.0, patch_id = "MH_TableHead",
  mature = FALSE, released_new = FALSE, wildborn = TRUE
)
# Run 50 reps x 1 step with p_cat = 1.0, p_excess = 0.25, k_egg = 2.0
# AND separately run 4 steps on the same initial mix so 3-mo capsules hatch at step 3!
m_c0 <- build_seasonal_model(
  bundle, sched_op, n_years = 1L, init_pop = init_empty_f, init_capsules = caps_mix,
  incubation_months = 7L, enable_catastrophe = TRUE, enable_dispersal = FALSE, enable_survey = FALSE,
  catastrophe_annual_prob = 1.0, catastrophe_adult_mort = p_cat_11_25
)
# Force only 1 month run to test elapsed=0 vs elapsed=3 survival simultaneously:
# Compare 1-month survival of 200 pure elapsed=0 vs 200 pure elapsed=3 capsules
caps_0 <- lapply(caps_mix, `[`, 1:100)
caps_3 <- lapply(caps_mix, `[`, 101:200)
m_cap_age0 <- build_seasonal_model(
  bundle, sched_op, n_years = 1L, init_pop = init_empty_f, init_capsules = caps_0,
  enable_catastrophe = TRUE, enable_dispersal = FALSE, enable_survey = FALSE,
  catastrophe_annual_prob = 1.0, catastrophe_adult_mort = 0.30
)
m_cap_age3 <- build_seasonal_model(
  bundle, sched_op, n_years = 1L, init_pop = init_empty_f, init_capsules = caps_3,
  enable_catastrophe = TRUE, enable_dispersal = FALSE, enable_survey = FALSE,
  catastrophe_annual_prob = 1.0, catastrophe_adult_mort = 0.30
)
r_cap0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_cap_age0, n_runs = 60L, seed = 904L))
r_cap3 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_cap_age3, n_runs = 60L, seed = 904L))
s1_cap0 <- mean(r_cap0$census$n_capsules[r_cap0$census$phase == "interval" & r_cap0$census$time == 0L]) / 100
s1_cap3 <- mean(r_cap3$census$n_capsules[r_cap3$census$phase == "interval" & r_cap3$census$time == 0L]) / 100
exp_cap_cat <- sched_op$params$H^(1 / 7) * (1 - 0.30)^bundle$params$catastrophe_egg_mort_mult

# Check depth-stratum differential survival (deep >15m vs shallow 0-15m under stratified global DO)
# Quick direct verification of capsule_incubation_hatch DO response:
caps_depth <- list(
  dam_id = seq_len(200L), patch_id = rep("MH_TableHead", 200L),
  depth_stratum = c(rep(">15m", 100L), rep("0-15m", 100L)),
  elapsed_months = rep(6L, 200L), lay_time = rep(-7L, 200L)
)
st_dep <- OpenPVA::pva_state(
  init_empty_f,
  globals = list(
    catastrophe_event = FALSE, capsules = caps_depth, n_capsules = 200L,
    egg_surv_month_deep = 0.10, egg_surv_month_shallow = 1.00
  )
)
h_proc_test <- .make_capsule_hatch_process()
h_proc_test$params <- list(incubation_months = 7L, H = 1.0, female_prob = 0.5,
                           tl_0_f = sched_op$female$tl_mm[1L], tl_0_m = sched_op$male$tl_mm[1L],
                           catastrophe_adult_mort = 0.0, catastrophe_egg_mort_mult = 2.0,
                           debug_drop_n = 0L, debug_drop_time = -1L)
set.seed(905L)
out_dep <- h_proc_test$run(st_dep, list(time = 0L, run = 1L, dt = 1 / 12), h_proc_test$params)
hatched_obs <- length(out_dep$state$population$id) - 1L

t14_ok <- all(cap_acc_ok$reconciled) && drop_caught &&
  abs(s1_cap0 - exp_cap_cat) < 0.03 && abs(s1_cap3 - exp_cap_cat) < 0.03 &&
  hatched_obs >= 95 && hatched_obs <= 125

add_res(assert_check(
  "T14", "Capsule conservation & incubation-wide exposure", t14_ok,
  sprintf("normal_ok=%s, drop200_caught=%s, s_cat(0mo)=%.3f, s_cat(3mo)=%.3f (exp %.3f), depth_hatch=%d/200",
          all(cap_acc_ok$reconciled), drop_caught, s1_cap0, s1_cap3, exp_cap_cat, hatched_obs),
  "reconciled=TRUE, -200 caught, 0mo==3mo==0.450, shallow~100 & deep~10 hatch", "< 0.03 / exact",
  "Independent ledger catches in-memory deletion and catastrophe affects all incubation ages + depth strata"
))

# ---------------------------------------------------------------------------
# T15: Shared exogenous CRN tapes & matched initial state across diverging actions
# ---------------------------------------------------------------------------
tape_ann <- generate_exogenous_tapes(n_runs = 30L, n_steps = 10L, dt = 1.0, params = bundle$params, seed = 202612L)
init_pop_t15 <- build_initial_population(bundle$params$n0_2014_free_swimming, sched_op)
m_crn_a0 <- build_annual_model(
  bundle, sched_op, n_steps = 10L, init_pop = init_pop_t15, env_tape = tape_ann,
  enable_catastrophe = TRUE, enable_dispersal = TRUE, enable_release = FALSE, enable_survey = FALSE,
  catastrophe_adult_mort = p_cat_11_25
)
m_crn_a7 <- build_annual_model(
  bundle, sched_op, n_steps = 10L, init_pop = init_pop_t15, env_tape = tape_ann,
  enable_catastrophe = TRUE, enable_dispersal = TRUE, enable_release = TRUE, enable_survey = FALSE,
  captive_release_annual_n = 40L, release_n_years = 5L,
  catastrophe_adult_mort = p_cat_11_25
)
m_crn_h65 <- build_annual_model(
  bundle, n_steps = 10L, init_pop = init_pop_t15, env_tape = tape_ann,
  enable_catastrophe = TRUE, enable_dispersal = TRUE, enable_release = FALSE, enable_survey = FALSE,
  catastrophe_adult_mort = p_cat_11_25, overrides = list(egg_hatch_surv_benign = 0.65)
)
res_c0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_crn_a0, n_runs = 30L, seed = 950L))
res_c7 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_crn_a7, n_runs = 30L, seed = 950L))
res_ch <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_crn_h65, n_runs = 30L, seed = 950L))

init_same <- identical(
  res_c0$census[res_c0$census$phase == "initial", c("run", "n_alive", "n_mature")],
  res_c7$census[res_c7$census$phase == "initial", c("run", "n_alive", "n_mature")]
) && identical(
  res_c0$census[res_c0$census$phase == "initial", c("run", "n_alive", "n_mature")],
  res_ch$census[res_ch$census$phase == "initial", c("run", "n_alive", "n_mature")]
)

cat_flags <- function(res) {
  ev <- res$events[res$events$phase == "interval" & res$events$event_type == "catastrophe", ]
  ev <- ev[order(ev$run, ev$time), ]
  ev$value
}
f0 <- cat_flags(res_c0); f7 <- cat_flags(res_c7); fh <- cat_flags(res_ch)
n_end_0 <- mean(res_c0$census$n_alive[res_c0$census$phase == "interval" & res_c0$census$time == 9L])
n_end_7 <- mean(res_c7$census$n_alive[res_c7$census$phase == "interval" & res_c7$census$time == 9L])
n_end_h <- mean(res_ch$census$n_alive[res_ch$census$phase == "interval" & res_ch$census$time == 9L])

t15_ok <- init_same && identical(f0, f7) && identical(f0, fh) && (length(f0) == 300L) &&
  (n_end_7 > n_end_0) && (n_end_h > n_end_0)

add_res(assert_check(
  "T15", "Shared exogenous CRN tapes & matched init across actions", t15_ok,
  sprintf("init_same=%s, cat_identical=(%s,%s), n_events=%d, N_end=(A0:%.1f, A7:%.1f, H65:%.1f)",
          init_same, identical(f0, f7), identical(f0, fh), length(f0), n_end_0, n_end_7, n_end_h),
  "matched init + 300/300 catastrophe flags bit-identical; A7 & H65 diverge upward", "exact",
  "Decoupled exogenous CRN tape & enforced identical starting states eliminate drift across actions"
))

# ---------------------------------------------------------------------------
# T16: Native monthly egg-stage prototype & head-to-head comparison
# ---------------------------------------------------------------------------
mlt0 <- build_monthly_life_table(sched_op, incubation_months = 0L)
mlt7 <- build_monthly_life_table(sched_op, incubation_months = 7L)
lt_nat_ok <- abs(mlt0$lambda_annualized - lt_op$lambda) < 1e-11 &&
  abs(mlt7$lambda_annualized - re_7$lambda) < 1e-11

# 10-egg cohort surviving dam removal, hatching at month 7, preserving mother_id
init_nat_dams <- OpenPVA::pva_population(
  sex = rep("F", 20L), age = rep(7L + 83L, 20L),
  stage = rep("free_swimming", 20L), depth_stratum = rep("free_swimming", 20L),
  patch_id = rep("MH_TableHead", 20L), mature = rep(TRUE, 20L),
  released_new = rep(FALSE, 20L), wildborn = rep(TRUE, 20L)
)
m_nat_dam <- build_seasonal_native_model(
  bundle, sched_op, n_years = 1L, init_pop = init_nat_dams, incubation_months = 7L,
  enable_dispersal = FALSE, enable_survey = FALSE, pedigree = FALSE, dam_removal_month = 0L
)
res_nat_dam <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_nat_dam, n_runs = 10L, seed = 960L))
# Step sequentially through t = 0..7 to verify eggs hatch at month 7 with non-NA mother_id!
sc_1 <- OpenPVA::compile_scenario(m_nat_dam, n_runs = 1L, seed = 960L)
st_walk <- sc_1$init_fun()
for (step_t in 0:7) {
  st_walk <- OpenPVA::execute_processes(st_walk, sc_1$processes, time = step_t, run = 1L, dt = 1 / 12)$state
}
hatched_pop <- st_walk$population
hatched_idx <- which(hatched_pop$stage == "free_swimming")
mothers_retained <- length(hatched_idx) > 100L && all(!is.na(hatched_pop$mother_id[hatched_idx])) &&
  all(hatched_pop$age[hatched_idx] == 7L)
dam_acc_ok <- all(OpenPVA::summarise_accounting(res_nat_dam)$reconciled)

# Head-to-head benchmark: full N0=3177 over 10 years (pedigree=FALSE, 30 runs parallel) & N0=400 3yr (pedigree=TRUE)
t0_g <- proc.time()[["elapsed"]]
m_bench_glob <- build_seasonal_model(bundle, sched_op, n_years = 10L, incubation_months = 7L, enable_survey = FALSE)
res_bench_glob <- OpenPVA::run_scenario(
  OpenPVA::compile_scenario(m_bench_glob, n_runs = 30L, seed = 961L),
  parallel = TRUE, workers = 2L
)
dt_glob <- proc.time()[["elapsed"]] - t0_g
g_glob <- estimate_ibm_growth_rate(res_bench_glob$census, t_min_years = 1, t_max_years = 10, dt_years = 1 / 12)

t0_n <- proc.time()[["elapsed"]]
m_bench_nat <- build_seasonal_native_model(bundle, sched_op, n_years = 10L, incubation_months = 7L, enable_survey = FALSE)
res_bench_nat <- OpenPVA::run_scenario(
  OpenPVA::compile_scenario(m_bench_nat, n_runs = 30L, seed = 961L),
  parallel = TRUE, workers = 2L
)
dt_nat <- proc.time()[["elapsed"]] - t0_n
g_nat <- estimate_ibm_growth_rate(res_bench_nat$census, t_min_years = 1, t_max_years = 10, dt_years = 1 / 12)

# Benchmark pedigree = TRUE on N0 = 400 free-swimming over 3 years
st_ped <- build_seasonal_initial_state(400L, sched_op, incubation_months = 7L, include_eggs_in_population = TRUE)
t0_p <- proc.time()[["elapsed"]]
m_nat_ped <- build_seasonal_native_model(bundle, sched_op, n_years = 3L, init_pop = st_ped$population,
                                         incubation_months = 7L, enable_survey = FALSE, pedigree = TRUE)
res_nat_ped <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_nat_ped, n_runs = 2L, seed = 962L))
dt_nat_ped <- proc.time()[["elapsed"]] - t0_p
max_N_tot_nat <- max(res_bench_nat$census$n_total_including_eggs)

bench_df <- data.frame(
  implementation = c("global_capsules_custom_process", "native_egg_stage_pedigree_off", "native_egg_stage_pedigree_on_N400_3yr"),
  elapsed_sec = round(c(dt_glob, dt_nat, dt_nat_ped), 2),
  n_runs = c(30L, 30L, 2L),
  realized_r = c(round(g_glob$mean_r, 5), round(g_nat$mean_r, 5), NA_real_),
  mother_id_retained = c(FALSE, TRUE, TRUE),
  native_accounting_only = c(FALSE, TRUE, TRUE),
  peak_living_agents = c(max(res_bench_glob$census$n_alive), max_N_tot_nat, max(res_nat_ped$census$n_total_including_eggs)),
  stringsAsFactors = FALSE
)
utils::write.csv(bench_df, "outputs/v0/native-vs-global-eggs.csv", row.names = FALSE)

t16_ok <- lt_nat_ok && mothers_retained && dam_acc_ok &&
  all(OpenPVA::summarise_accounting(res_bench_nat)$reconciled) &&
  abs(g_nat$mean_r - re_7$r) < 0.003

add_res(assert_check(
  "T16", "Native egg stage vs global capsules comparison", t16_ok,
  sprintf("lt_diff=(%.1e,%.1e), damless_mothers=%s, r_nat=%.5f (mcse=%.5f, %.2fs vs glob %.2fs), ped3yr=%.2fs",
          abs(mlt0$lambda_annualized - lt_op$lambda), abs(mlt7$lambda_annualized - re_7$lambda),
          mothers_retained, g_nat$mean_r, g_nat$mcse_r, dt_nat, dt_glob, dt_nat_ped),
  "lt exact <1e-11, mother_id=TRUE, r~0.09317", "<1e-11 / <0.003",
  "Native OpenPVA egg stage passes life_table_metrics(), retains mother_id, reconciles, and runs pedigree=TRUE"
))

# ---------------------------------------------------------------------------
# T17: O1-O4 harbour physics, mass conservation, zero-injection & double-count guard
# ---------------------------------------------------------------------------
phys_checks <- logical()
tape_o <- generate_exogenous_tapes(n_runs = 2L, n_steps = 12L, dt = 1 / 12, params = bundle$params, seed = 970L)
tape_wet <- generate_exogenous_tapes(n_runs = 2L, n_steps = 12L, dt = 1 / 12, params = bundle$params,
                                     seed = 970L, climate_regime = "adverse_wet")

for (pm in c("O1", "O2", "O3", "O4")) {
  st_a0 <- st_a2 <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0)
  do_a0 <- matrix(0, 3, 3); do_inj <- matrix(0, 3, 3)
  for (ti in 1:12) {
    ts <- list(z_basin = tape_o$z_basin[1, ti], z_inflow = tape_o$z_inflow[1, ti],
               river_flow_m3s = tape_o$river_flow_m3s[1, ti], halocline_m = tape_o$halocline_m[1, ti],
               temp_c = tape_o$temp_c[1, ti], u_outage = tape_o$u_outage[1, ti])
    r0 <- simulate_harbour_oxygen(ts, st_a0, pm, "imas_epa",
                                  list(o2_inject_tpd = 0, farm_load_cut_frac = 0, outage_prob = 0),
                                  bundle$params, dt = 1 / 12)
    r2 <- simulate_harbour_oxygen(ts, st_a2, pm, "imas_epa",
                                  list(o2_inject_tpd = 10.3, farm_load_cut_frac = 0, outage_prob = 0),
                                  bundle$params, dt = 1 / 12)
    st_a0 <- r0$state_phys; st_a2 <- r2$state_phys
    do_a0 <- r0$do_mat; do_inj <- r2$do_mat
    l2 <- r2$ledger
    phys_checks[paste0(pm, "_cons_", ti)] <- (l2$o2_habitat_eff_tpd >= 0) &&
      (l2$o2_habitat_eff_tpd <= l2$o2_retained_tpd + 1e-12) &&
      (l2$o2_retained_tpd <= l2$o2_injected_nom_tpd + 1e-12)
    phys_checks[paste0(pm, "_zero_", ti)] <- r0$ledger$o2_habitat_eff_tpd == 0 &&
      r0$ledger$o2_copiotroph_loss_tpd == 0
  }
  if (pm %in% c("O2", "O3", "O4")) {
    # Deep injection alone produces ZERO direct change in 0-5m and 5-15m!
    phys_checks[paste0(pm, "_no_mid_plume")] <- max(abs(do_inj[, c("0-5m", "5-15m")] - do_a0[, c("0-5m", "5-15m")])) < 1e-12
    phys_checks[paste0(pm, "_deep_gain")] <- all(do_inj[, ">15m"] > do_a0[, ">15m"])
  }
}

# Check O3 copiotroph loss vanishes at 100% farm cut / zero labile substrate + 3-yr lag decay
st_cut <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0, o2_mid_t = NULL, o2_deep_t = NULL)
for (ti in 1:12) {
  ts <- list(z_basin = 0, z_inflow = 0, river_flow_m3s = 350, halocline_m = 6.5, temp_c = 15, u_outage = 0.9)
  rc <- simulate_harbour_oxygen(ts, st_cut, "O3", "imas_epa",
                                list(o2_inject_tpd = 0, farm_load_cut_frac = 1.0, outage_prob = 0),
                                bundle$params, dt = 1 / 12)
  st_cut <- rc$state_phys
}
phys_checks["O3_lag_decay"] <- abs(st_cut$sed_load_frac - exp(-1 / bundle$params$farm_sediment_recovery_lag_yr)) < 1e-12

# Check O4 evolving O2 mass-balance closure & dynamic deep inventory trajectory
st_o4_trace <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0, o2_mid_t = NULL, o2_deep_t = NULL)
o4_inv <- numeric(12L); o4_err <- numeric(12L)
for (ti in 1:12) {
  ts <- list(z_basin = tape_o$z_basin[1, ti], z_inflow = tape_o$z_inflow[1, ti],
             river_flow_m3s = tape_o$river_flow_m3s[1, ti], halocline_m = tape_o$halocline_m[1, ti],
             temp_c = tape_o$temp_c[1, ti], u_outage = tape_o$u_outage[1, ti])
  ro4 <- simulate_harbour_oxygen(ts, st_o4_trace, "O4", "imas_epa",
                                 list(o2_inject_tpd = 0, farm_load_cut_frac = 0.50, outage_prob = 0),
                                 bundle$params, dt = 1 / 12)
  st_o4_trace <- ro4$state_phys
  o4_inv[ti] <- ro4$ledger$o2_deep_inventory_t
  o4_err[ti] <- ro4$ledger$o2_mass_closure_err_t
}
phys_checks["O4_mass_closure"] <- max(abs(o4_err)) < 1e-9 && stats::sd(o4_inv) > 5.0

# Check non-tautological O4 wallis_lower stress test (4 recharge months + 2 closure months) & spatial plume siting
st_w_trace <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0, o2_mid_t = NULL, o2_deep_t = NULL)
w_err <- numeric(6L); w_degas <- numeric(6L)
for (ti in 1:6) {
  is_rec <- ti <= 4L
  ts_w <- list(
    z_basin = if (is_rec) 2.2 else -1.5, z_inflow = if (is_rec) 2.2 else -1.5,
    river_flow_m3s = if (is_rec) 80 else 390, halocline_m = if (is_rec) 4.0 else 8.5,
    temp_c = if (is_rec) 11.5 else 17.5, u_outage = 0.9
  )
  rw <- simulate_harbour_oxygen(ts_w, st_w_trace, "O4", "wallis_lower",
                                list(o2_inject_tpd = 0, farm_load_cut_frac = 0.50, outage_prob = 0),
                                bundle$params, dt = 1 / 12)
  st_w_trace <- rw$state_phys
  stopifnot(identical(rw$ledger$recharge_open, is_rec))
  w_err[ti] <- rw$ledger$o2_mass_closure_err_t
  w_degas[ti] <- rw$ledger$o2_degas_or_floor_tpd
}
phys_checks["O4_wallis_stress_closure"] <- max(abs(w_err)) < 1e-9 && all(is.finite(w_degas))

ts_pl <- list(z_basin = 0, z_inflow = 0, river_flow_m3s = 220, halocline_m = 6.0, temp_c = 15.0, u_outage = 0.9)
st_pl0 <- list(sed_load_frac = 1.0, flow_carry_m3s = 0.0, o2_mid_t = 5000, o2_deep_t = 4000)
r_pl_th <- simulate_harbour_oxygen(ts_pl, st_pl0, "O4", "imas_epa",
                                   list(o2_inject_tpd = 10.3, farm_load_cut_frac = 0, outage_prob = 0,
                                        plume_zone_weights = c(0.85, 0.10, 0.05)),
                                   bundle$params, dt = 1 / 12)
r_pl_wh <- simulate_harbour_oxygen(ts_pl, st_pl0, "O4", "imas_epa",
                                   list(o2_inject_tpd = 10.3, farm_load_cut_frac = 0, outage_prob = 0,
                                        plume_zone_weights = c(0.05, 0.10, 0.85)),
                                   bundle$params, dt = 1 / 12)
plume_delta <- r_pl_th$do_mat[, ">15m"] - r_pl_wh$do_mat[, ">15m"]
phys_checks["O4_spatial_plume_siting"] <- plume_delta["MH_TableHead"] > 0.5 && plume_delta["MH_WHA"] < -1.0

# Check O4 causal hydro flow-window (no foresight, explicit storage closure, real water shifted) & non-redundant halocline gate
tape_gate <- generate_exogenous_tapes(n_runs = 20L, n_steps = 24L, dt = 1 / 12, params = bundle$params, seed = 975L)
q_active <- c(320, 290, 240, 225, 210, 235, 360, 420, 450, 410, 340, 280)
q_win <- apply_hydro_flow_window(q_active, dt = 1 / 12, flow_window = TRUE)
q_future_pert <- q_active; q_future_pert[12L] <- 650
q_win_pert <- apply_hydro_flow_window(q_future_pert, dt = 1 / 12, flow_window = TRUE)
vol_closure_err <- attr(q_win, "vol_closure_err_m3")
vol_withheld <- attr(q_win, "vol_withheld_m3")
phys_checks["O4_flow_causal_and_conserved"] <- !is.null(vol_closure_err) &&
  abs(vol_closure_err) < 1e-6 &&
  (vol_withheld > 1e8) &&
  identical(as.numeric(q_win[1:11]), as.numeric(q_win_pert[1:11]))
phys_checks["O4_halocline_non_redundant"] <- any(tape_gate$river_flow_m3s < 200 & tape_gate$halocline_m > 6.0) &&
  any(tape_gate$river_flow_m3s < 200 & tape_gate$halocline_m <= 6.0)
phys_checks["O4_wet_lower_do"] <- mean(tape_wet$river_flow_m3s) > mean(tape_o$river_flow_m3s)

# Check non-double-counting error guard
guard_err <- tryCatch({
  make_tape_catastrophe_process(tape_ann, p_cat_11_25, 1.5, 2.0, prob_annual = 0.15,
                                acute_hypoxia_mode = "resolved_do_extremes")
  FALSE
}, error = function(e) TRUE)
phys_checks["non_double_count_guard"] <- guard_err

t17_ok <- all(phys_checks)
add_res(assert_check(
  "T17", "O1-O4 physics, mass balance, causal hydro & plume siting", t17_ok,
  sprintf("%d/%d PASS; wallis_err=%.1e, sed_lag=%.4f, vol_err=%.1e m3, withheld=%.2e m3, plume_TH-WHA=(+%.2f,%.2f)",
          sum(phys_checks), length(phys_checks), max(abs(c(o4_err, w_err))), st_cut$sed_load_frac,
          abs(vol_closure_err), vol_withheld, plume_delta["MH_TableHead"], plume_delta["MH_WHA"]),
  "100% pass, O4 closure <1e-9 t, causal hydro closure <1e-6 m3, spatial plume >0.5pp", "1e-6 / exact",
  "Non-tautological O4 closure passes wallis_lower stress test, causal A6 conserves water with zero foresight, and plume weights shift zones"
))

# ---------------------------------------------------------------------------
# T18: V1 public historical data & CKMR out-of-sample lock integrity
# ---------------------------------------------------------------------------
h_obs <- utils::read.csv("data/historical-observations.csv", stringsAsFactors = FALSE)
h_aux <- utils::read.csv("data/historical-auxiliary-targets.csv", stringsAsFactors = FALSE)
h_frc <- utils::read.csv("data/historical-forcing-2005-2025.csv", stringsAsFactors = FALSE)
ckmr_rows <- h_aux[h_aux$status == "LOCKED_OUT_OF_SAMPLE", , drop = FALSE]
t18_ok <- nrow(h_obs) == 6L && nrow(h_aux) == 15L && nrow(h_frc) == 42L &&
  all(nzchar(h_obs$data_tier) & nzchar(h_obs$source)) &&
  all(nzchar(h_frc$data_tier) & nzchar(h_frc$source)) &&
  nrow(ckmr_rows) == 3L && all(is.na(ckmr_rows$observed_value)) &&
  all(h_frc$gillnet_mort_annual[h_frc$year >= 2025] == 0.002) &&
  any(h_frc$known_acute_event == "2019_telemetry_event")

add_res(assert_check(
  "T18", "V1 historical data & CKMR pre-registration lock", t18_ok,
  sprintf("obs=%d, aux=%d (ckmr_locked=%d all NA), forcing=%d rows",
          nrow(h_obs), nrow(h_aux), nrow(ckmr_rows), nrow(h_frc)),
  "obs=6, aux=15 (3 locked NA), forcing=42 (2005-2025)", "exact",
  "Public V1 observation/forcing tables verified with attribution tiers and strict CKMR lock"
))

# ---------------------------------------------------------------------------
# T19: End-to-end DO-demography coupling, time scaling & coupled A0/A2/A4/A6
# ---------------------------------------------------------------------------
m_egg_target <- do_survival_modifier(32.0, 32.0, 0.15, floor = 0.10, dt = 7 / 12, ref_duration_yr = 7 / 12)
m_egg_step <- do_survival_modifier(32.0, 32.0, 0.15, floor = 0.10, dt = 1 / 12, ref_duration_yr = 7 / 12)
m_fs_target <- do_survival_modifier(18.0, 18.0, 0.20, floor = 0.25, dt = 1.0, ref_duration_yr = 1.0)
m_fs_step <- do_survival_modifier(18.0, 18.0, 0.20, floor = 0.25, dt = 1 / 12, ref_duration_yr = 1.0)
scale_ok <- abs(m_egg_step^7 - m_egg_target) < 1e-12 && abs(m_fs_step^12 - m_fs_target) < 1e-12

# Run complete seasonal IBM under O4 across A0, A2 (10.3 t/d), A4 (50% cut), A6 (hydro flow window)
tape_o4_ibm <- generate_exogenous_tapes(n_runs = 6L, n_steps = 36L, dt = 1 / 12, params = bundle$params, seed = 42L)
init_o4_st <- build_seasonal_initial_state(bundle$params$n0_2014_free_swimming, sched_op, incubation_months = 7L)
run_o4_sea <- function(act_list) {
  m <- build_seasonal_model(
    bundle, sched_op, n_years = 3L,
    init_pop = init_o4_st$population, init_capsules = init_o4_st$capsules,
    enable_survey = FALSE, env_tape = tape_o4_ibm, phys_model = "O4", action = act_list
  )
  OpenPVA::run_scenario(OpenPVA::compile_scenario(m, n_runs = 6L, seed = 101L))
}
r_o4_a0 <- run_o4_sea(list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0))
r_o4_a2 <- run_o4_sea(list(o2_inject_tpd = 10.3, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0))
r_o4_a4 <- run_o4_sea(list(o2_inject_tpd = 0, farm_load_cut_frac = 0.50, hydro_flow_window = FALSE, outage_prob = 0))
r_o4_a6 <- run_o4_sea(list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = TRUE, outage_prob = 0))

ext_n_end <- function(res, t_end = 35L) res$census$n_alive[res$census$phase == "interval" & res$census$time == t_end]
nv_0 <- ext_n_end(r_o4_a0); nv_2 <- ext_n_end(r_o4_a2); nv_4 <- ext_n_end(r_o4_a4); nv_6 <- ext_n_end(r_o4_a6)
n_s0 <- mean(nv_0); n_s2 <- mean(nv_2); n_s4 <- mean(nv_4); n_s6 <- mean(nv_6)
mcse_fn <- function(v) stats::sd(v) / sqrt(length(v))
d_20 <- nv_2 - nv_0; d_40 <- nv_4 - nv_0; d_60 <- nv_6 - nv_0; d_64 <- nv_6 - nv_4

# Native seasonal & annual coupled A4 vs A0 verification
init_o4_nat <- build_seasonal_initial_state(600L, sched_op, incubation_months = 7L, include_eggs_in_population = TRUE)$population
r_nat_o4_0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_seasonal_native_model(bundle, sched_op, n_years = 2L, init_pop = init_o4_nat, enable_survey = FALSE,
                              env_tape = tape_o4_ibm, phys_model = "O4",
                              action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0)),
  n_runs = 4L, seed = 102L
))
r_nat_o4_4 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_seasonal_native_model(bundle, sched_op, n_years = 2L, init_pop = init_o4_nat, enable_survey = FALSE,
                              env_tape = tape_o4_ibm, phys_model = "O4",
                              action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0.50, hydro_flow_window = FALSE, outage_prob = 0)),
  n_runs = 4L, seed = 102L
))
n_nat_0 <- mean(ext_n_end(r_nat_o4_0, 23L)); n_nat_4 <- mean(ext_n_end(r_nat_o4_4, 23L))

tape_o4_ann <- generate_exogenous_tapes(n_runs = 6L, n_steps = 5L, dt = 1.0, params = bundle$params, seed = 42L)
init_o4_ann <- build_initial_population(800L, sched_op)
r_ann_o4_0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_annual_model(bundle, sched_op, n_steps = 5L, init_pop = init_o4_ann, enable_survey = FALSE,
                     env_tape = tape_o4_ann, phys_model = "O4",
                     action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0, hydro_flow_window = FALSE, outage_prob = 0)),
  n_runs = 6L, seed = 103L
))
r_ann_o4_4 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_annual_model(bundle, sched_op, n_steps = 5L, init_pop = init_o4_ann, enable_survey = FALSE,
                     env_tape = tape_o4_ann, phys_model = "O4",
                     action = list(o2_inject_tpd = 0, farm_load_cut_frac = 0.50, hydro_flow_window = FALSE, outage_prob = 0)),
  n_runs = 6L, seed = 103L
))
n_ann_0 <- mean(ext_n_end(r_ann_o4_0, 4L)); n_ann_4 <- mean(ext_n_end(r_ann_o4_4, 4L))

utils::write.csv(
  data.frame(
    action = c("A0_status_quo", "A2_o2_inject_10.3tpd", "A4_farm_cut_50pct", "A6_hydro_flow_window", "A6_minus_A4"),
    seasonal_N_end_3yr = round(c(n_s0, n_s2, n_s4, n_s6, NA_real_), 2),
    delta_vs_A0_or_contrast = round(c(0, mean(d_20), mean(d_40), mean(d_60), mean(d_64)), 2),
    mcse_paired = round(c(0, mcse_fn(d_20), mcse_fn(d_40), mcse_fn(d_60), mcse_fn(d_64)), 2),
    stringsAsFactors = FALSE
  ),
  "outputs/v0/o4-coupled-contrasts.csv",
  row.names = FALSE
)

t19_ok <- scale_ok &&
  !identical(r_o4_a0$census, r_o4_a2$census) &&
  !identical(r_o4_a0$census, r_o4_a4$census) &&
  !identical(r_o4_a0$census, r_o4_a6$census) &&
  (n_s2 > n_s0) && (n_s4 > n_s0) && (n_s6 > n_s0) &&
  (n_nat_4 > n_nat_0) && (n_ann_4 > n_ann_0)

add_res(assert_check(
  "T19", "End-to-end DO-demography coupling, time scaling & MCSEs", t19_ok,
  sprintf("scale=%s; A0=%.1f, A2-A0=+%.1f(%.1f), A4-A0=+%.1f(%.1f), A6-A0=+%.1f(%.1f), A6-A4=%.1f(%.1f); Nat=(%.1f->%.1f); Ann=(%.1f->%.1f)",
          scale_ok, n_s0, mean(d_20), mcse_fn(d_20), mean(d_40), mcse_fn(d_40),
          mean(d_60), mcse_fn(d_60), mean(d_64), mcse_fn(d_64), n_nat_0, n_nat_4, n_ann_0, n_ann_4),
  "m_step^7==m_target; A2, A4, causal A6 > A0 across models with paired MCSE", "1e-12 / strict >",
  "DO stress integrates over exact exposure time scale and propagates into A2/A4/causal-A6 trajectories"
))

# ---------------------------------------------------------------------------
# T20: All 6 residual implementation defect regression tests
# ---------------------------------------------------------------------------
d_checks <- logical()

# 1. Native VBGF maturity branch preserves r = 0.05716 (not 0.09317!) & m_cy_updated preserves age 17
sched_vbgf_t20 <- build_life_schedule(bundle$rates_table, params = bundle$params, maturity_col = "p_mature_vbgf")
re_vbgf_t20 <- exact_renewal_lambda(sched_vbgf_t20, delay_years = 7 / 12)
m_nat_vbgf <- build_seasonal_native_model(bundle, sched_vbgf_t20, n_years = 1L, enable_survey = FALSE)
rt_vbgf <- m_nat_vbgf$rates$rates
lt_nat_vbgf <- OpenPVA::life_table_metrics(
  rt_vbgf$p_surv_month[rt_vbgf$sex == "F"],
  rt_vbgf$daughters_per_female_month[rt_vbgf$sex == "F"],
  timing = "post_breeding", plus_group = FALSE
)
r_nat_vbgf_ann <- log(lt_nat_vbgf$lambda) * 12
sched_mcy_t20 <- build_life_schedule(bundle$rates_table, params = bundle$params, max_age = 17L, longevity_mode = "m_cy_updated")
m_nat_mcy <- build_seasonal_native_model(bundle, sched_mcy_t20, n_years = 1L, enable_survey = FALSE)
rt_mcy <- m_nat_mcy$rates$rates
d_checks["native_vbgf_preserved"] <- abs(r_nat_vbgf_ann - re_vbgf_t20$r) < 1e-4 && abs(r_nat_vbgf_ann - 0.05716) < 2e-3
d_checks["native_mcy_preserved"] <- max(rt_mcy$age_min) == (7L + 12L * 17L) &&
  max(abs(rt_mcy$p_surv_month[rt_mcy$sex == "F" & rt_mcy$age_min >= 7L] -
            build_monthly_life_table(sched_mcy_t20, 7L)$survival_f[-1:-7])) < 1e-12

# 2. Initial egg depth share balanced within <2% across BOTH sexes AND EVERY incubation age (native & global)
st_bal_nat <- build_seasonal_initial_state(bundle$params$n0_2014_free_swimming, sched_op, 7L, deep_share = 0.50, include_eggs_in_population = TRUE)$population
egg_m <- st_bal_nat$stage == "egg"
sex_deep_f <- mean(st_bal_nat$depth_stratum[egg_m & st_bal_nat$sex == "F"] == ">15m")
sex_deep_m <- mean(st_bal_nat$depth_stratum[egg_m & st_bal_nat$sex == "M"] == ">15m")
age_deep_nat <- tapply(st_bal_nat$depth_stratum[egg_m] == ">15m", st_bal_nat$age[egg_m], mean)
st_bal_glob <- build_seasonal_initial_state(bundle$params$n0_2014_free_swimming, sched_op, 7L, deep_share = 0.50, include_eggs_in_population = FALSE)$capsules
age_deep_glob <- tapply(st_bal_glob$depth_stratum == ">15m", st_bal_glob$elapsed_months, mean)
d_checks["egg_depth_balanced"] <- max(abs(c(sex_deep_f, sex_deep_m, age_deep_nat, age_deep_glob) - 0.50)) < 0.02

# 3. Annual model with supplied sched_op (age 13) + overrides = list(max_age = 10L) kills age 10+ cleanly
init_a10 <- build_initial_population(800L, sched_op)
r_a13 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_annual_model(bundle, sched_op, n_steps = 5L, init_pop = init_a10, enable_survey = FALSE),
  n_runs = 20L, seed = 104L
))
r_a10_ovr <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_annual_model(bundle, sched_op, n_steps = 5L, init_pop = init_a10, enable_survey = FALSE, overrides = list(max_age = 10L)),
  n_runs = 20L, seed = 104L
))
d_checks["ann_maxage10_override"] <- max(r_a13$census$n_max_age_obs) >= 12L &&
  max(r_a10_ovr$census$n_max_age_obs[r_a10_ovr$census$phase == "interval"]) <= 10L &&
  mean(r_a10_ovr$census$n_alive[r_a10_ovr$census$phase == "interval" & r_a10_ovr$census$time == 0L]) <
    mean(r_a13$census$n_alive[r_a13$census$phase == "interval" & r_a13$census$time == 0L]) &&
  mean(r_a10_ovr$census$n_alive[r_a10_ovr$census$phase == "interval" & r_a10_ovr$census$time == 4L]) <
    mean(r_a13$census$n_alive[r_a13$census$phase == "interval" & r_a13$census$time == 4L])

# 4. Bundle captive_release_annual_n = 40 & captive_release_age = 2 propagates cleanly without explicit args
b_rel2 <- bundle
b_rel2$params$captive_release_annual_n <- 40L
b_rel2$params$captive_release_age <- 2L
init_rel2 <- build_initial_population(300L, sched_op)
r_rel_off <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_annual_model(b_rel2, sched_op, n_steps = 2L, init_pop = init_rel2, enable_release = FALSE, enable_survey = FALSE),
  n_runs = 1L, seed = 105L
))
r_rel_on <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_annual_model(b_rel2, sched_op, n_steps = 2L, init_pop = init_rel2, enable_release = TRUE, enable_survey = FALSE),
  n_runs = 1L, seed = 105L
))
d_checks["ann_bundle_release_age2"] <- (r_rel_on$census$n_age2[r_rel_on$census$phase == "interval" & r_rel_on$census$time == 0L] -
  r_rel_off$census$n_age2[r_rel_off$census$phase == "interval" & r_rel_off$census$time == 0L]) == 40L

# 5. Pre-step-0 deletion of 200 capsules trips verify_capsule_accounting() at t == 0 with res_cont == -200
r_cap_pre0 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(
  build_seasonal_model(bundle, sched_op, n_years = 1L, enable_survey = FALSE, overrides = list(n0_2014_free_swimming = 1200L)),
  n_runs = 1L, seed = 106L
))
n0_c_true <- r_cap_pre0$census$n_capsules[r_cap_pre0$census$phase == "initial"][1L]
acc_pre0_bad <- verify_capsule_accounting(r_cap_pre0, init_n_capsules = n0_c_true + 200L)
d_checks["pre_step0_cap_caught"] <- !acc_pre0_bad$reconciled[acc_pre0_bad$time == 0L] &&
  acc_pre0_bad$res_cont[acc_pre0_bad$time == 0L] == -200

# 6. Persistent replicate- & step-indexed CRN tapes stay bit-identical on n_runs 2->3 and n_steps 12->24
tp_2_12 <- generate_exogenous_tapes(2L, 12L, dt = 1 / 12, params = bundle$params, seed = 555L)
tp_3_12 <- generate_exogenous_tapes(3L, 12L, dt = 1 / 12, params = bundle$params, seed = 555L)
tp_2_24 <- generate_exogenous_tapes(2L, 24L, dt = 1 / 12, params = bundle$params, seed = 555L)
tape_fields <- c("z_basin", "z_inflow", "z_halo", "u_catastrophe", "u_outage", "river_flow_m3s", "halocline_m", "temp_c")
d_checks["crn_expand_runs"] <- all(vapply(tape_fields, function(nm) identical(tp_2_12[[nm]], tp_3_12[[nm]][1:2, , drop = FALSE]), logical(1)))
d_checks["crn_expand_steps"] <- all(vapply(tape_fields, function(nm) identical(tp_2_12[[nm]], tp_2_24[[nm]][, 1:12, drop = FALSE]), logical(1)))

t20_ok <- all(d_checks)
add_res(assert_check(
  "T20", "All 6 residual implementation defect regressions", t20_ok,
  sprintf("%d/%d checks PASS; r_vbgf=%.5f, egg_depth_max_skew=%.4f, crn=(%s,%s)",
          sum(d_checks), length(d_checks), r_nat_vbgf_ann,
          max(abs(c(sex_deep_f, sex_deep_m, age_deep_nat, age_deep_glob) - 0.50)),
          d_checks[["crn_expand_runs"]], d_checks[["crn_expand_steps"]]),
  "8/8 sub-checks PASS", "exact / <0.02",
  "VBGF/m_cy preserved, stratified egg depth balanced, max_age override & bundle release age=2 work, pre-t0 deletion caught, CRN prefix preserved"
))

# ---------------------------------------------------------------------------
# T21: Empirical EPA/BEMP ingestion (Aug 2024 sonde), MHOP 2025 & V1 fold guard
# ---------------------------------------------------------------------------
do_mo <- utils::read.csv("data/historical-do-monthly.csv", stringsAsFactors = FALSE)
tp_mo <- utils::read.csv("data/historical-temp-monthly.csv", stringsAsFactors = FALSE)
st_map <- utils::read.csv("data/epa-bemp-site-mapping.csv", stringsAsFactors = FALSE)
sv_eff <- utils::read.csv("data/historical-survey-effort.csv", stringsAsFactors = FALSE)

bemp_months_n <- nrow(unique(do_mo[do_mo$n_sites_bemp > 0, c("year", "month")]))
epa_years <- range(do_mo$year[do_mo$n_sites_epa > 0])
aug_sep_recov <- all(do_mo$data_tier[do_mo$zone != "Harbour_All" & do_mo$year == 2021 & do_mo$month %in% c(8L, 9L)] == "empirical_sonde_direct")
emp_22_deep <- h_frc$do_emp_deep_pct[h_frc$year == 2022 & h_frc$season == "cool"]
emp_24_deep <- h_frc$do_emp_deep_pct[h_frc$year == 2024 & h_frc$season == "cool"]
span <- h_aux[h_aux$period %in% c("2021-2025", "2011-2025"), , drop = FALSE]
leak_rows <- span[span$status != "FULL_SAMPLE_ONLY_SPANS_CV_FOLDS" |
                  span$cv_fold_scope != "diagnostic_only_no_likelihood", , drop = FALSE]

t21_ok <- nrow(st_map) >= 40L && nrow(tp_mo) > 1000L && bemp_months_n == 169L &&
  epa_years[1L] == 1993L && epa_years[2L] == 2026L && aug_sep_recov &&
  sum(h_frc$do_data_tier %in% c("empirical_sonde_bemp", "empirical_sonde_direct", "empirical_bemp_epa", "empirical_epa_sparse")) >= 40L &&
  h_frc$mhop_injected_tpd[h_frc$year == 2025 & h_frc$season == "cool"] >= 2.0 &&
  (emp_24_deep - emp_22_deep) > 15.0 &&
  identical(as.integer(h_obs$net_deployments), c(328L, 380L, 420L, 300L, 315L, 424L)) &&
  identical(as.integer(h_obs$cpue_catches), c(158L, 45L, 24L, 57L, 101L, 105L)) &&
  identical(as.integer(h_obs$spatial_catch_total), c(163L, 45L, 25L, 57L, 102L, 105L)) &&
  identical(as.integer(h_obs$length_sample_n), c(161L, 44L, 24L, 50L, 99L, 104L)) &&
  identical(as.integer(h_obs$juveniles_lt600mm_n), c(30L, 1L, 6L, 10L, 11L, 8L)) &&
  max(abs(h_obs$wha_raw_catch_share - c(0.09, 0.18, 0.52, 0.39, 0.46, 0.44))) < 1e-9 &&
  nrow(span) == 2L && nrow(leak_rows) == 0L && nrow(sv_eff) == 6L &&
  abs(h_aux$observed_value[h_aux$target_id == "telemetry_2019_km_surv_348d"] - 0.434) < 0.002 &&
  all(h_aux$status[grep("^mh_2014_share_", h_aux$target_id)] == "PROVISIONAL_POP_ALLOCATION_NOT_TARGET") &&
  identical(h_obs$wha_n_fig8, c(14L,8L,13L,22L,47L,46L)) &&
  identical(h_obs$th_n_fig8, c(111L,32L,6L,30L,52L,47L)) &&
  all(h_aux$status[grep("^mh_2014_raw_catch_share_(tablehead|wha)$", h_aux$target_id)] == "SITE_DIAGNOSTIC_AND_SENSITIVITY_ONLY") &&
  identical(h_aux$status[h_aux$target_id == "mh_2014_raw_catch_share_other"], "RESIDUAL_NOT_SCORED")

add_res(assert_check(
  "T21", "Empirical EPA/BEMP/sonde data, Fig. 8 denominators & V1 fold guard", t21_ok,
  sprintf("BEMP_mo=%d, sonde_AugSep21=%s, emp_frc=%d/42, 2025c_MHOP=%.2f, 22->24_deep=+%.1f pp, cv_leaks=%d",
          bemp_months_n, aug_sep_recov,
          sum(h_frc$do_data_tier %in% c("empirical_sonde_bemp", "empirical_sonde_direct", "empirical_bemp_epa", "empirical_epa_sparse")),
          h_frc$mhop_injected_tpd[h_frc$year == 2025 & h_frc$season == "cool"],
          emp_24_deep - emp_22_deep, nrow(leak_rows)),
  "169 BEMP mo, Aug-Sep21 recovered, >=40/42 emp forcing, Fig8 totals=(163..105), 0 leaks", "exact",
  "Aug 2024 direct sonde, Ross 2026 MHOP timeline, Fig. 8 totals (2024 WHA=47 of 102), and deduplicated CV locks verified"
))

# ---------------------------------------------------------------------------
# T22: V25-01 backlog reprex compilation & O3-O4 structural A2 bound check
# ---------------------------------------------------------------------------
pop_v25 <- OpenPVA::pva_population(
  sex = c("F"), age = c(90L), stage = c("free_swimming"), mature = TRUE
)
m_v25 <- OpenPVA::pva_model(
  init = pop_v25, n_steps = 8L, dt = 1 / 12, pedigree = TRUE, fields = list(stage = "free_swimming")
) |>
  OpenPVA::step_survival(probability = 0.96) |>
  OpenPVA::step_age(1L) |>
  OpenPVA::step_assign("stage", "free_swimming", select = ~ stage == "egg" & age >= 7L) |>
  OpenPVA::step_reproduction(
    ~ ifelse(stage == "free_swimming" & sex == "F" & mature & age == 91L, 1, 0),
    OpenPVA::litter_poisson(10), OpenPVA::offspring_sex_bernoulli(0.5),
    newborn_fields = list(stage = "egg", mature = FALSE)
  ) |>
  OpenPVA::step_remove(probability = 1, eligible = ~ stage == "free_swimming" & age > 7L, when = ~ time == 0L) |>
  OpenPVA::step_census(metrics = list(n_fs = ~ sum(stage == "free_swimming"), n_eggs = ~ sum(stage == "egg")))
res_v25 <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_v25, n_runs = 5L, seed = 1L))
v25_acc_ok <- all(OpenPVA::summarise_accounting(res_v25)$reconciled)
v25_hatched <- max(res_v25$census$n_fs[res_v25$census$phase == "interval" & res_v25$census$time == 7L]) > 0L

f_a2_def <- o3_o4_structural_a2_fraction(eta = 0.75, w = 0.35)
f_a2_max <- o3_o4_structural_a2_fraction(eta = 1.00, w = 0.80)
t22_ok <- v25_acc_ok && v25_hatched &&
  abs(f_a2_def - (0.70 * 0.75 * 0.35 / (1 + 0.25 * 0.75))) < 1e-12 &&
  abs(f_a2_max - 0.448) < 1e-12

add_res(assert_check(
  "T22", "V25-01 reprex execution & O3-O4 structural A2 bound", t22_ok,
  sprintf("v25_acc=%s, hatched=%s, f_A2_def=%.5f, f_A2_max=%.5f",
          v25_acc_ok, v25_hatched, f_a2_def, f_a2_max),
  "reconciled=TRUE, hatched>0, f_A2=(0.15474, 0.44800)", "1e-12 / exact",
  "Corrected V25-01 reprex compiles/hatches natively and O3-O4 structural equilibrium bound matches analytically"
))

# ---------------------------------------------------------------------------
# T23: Aug 2024 sonde recovery, logger vs cast discrepancy & Moreno 2020 KM
# ---------------------------------------------------------------------------
mf_v1 <- utils::read.csv("data/historical-forcing-monthly-2011-2025.csv", stringsAsFactors = FALSE)
lm_v1 <- utils::read.csv("data/historical-logger-monthly.csv", stringsAsFactors = FALSE)
ld_v1 <- utils::read.csv("data/logger-vs-profile-diagnostics.csv", stringsAsFactors = FALSE)
sonde_cells <- sum(mf_v1$zone != "Harbour_All" & mf_v1$primary_sat_source == "direct_sonde_odosat_aug2024")
sonde_mo <- nrow(unique(mf_v1[mf_v1$zone != "Harbour_All" & mf_v1$primary_sat_source == "direct_sonde_odosat_aug2024", c("year", "month")]))
wha_apr19_log <- ld_v1[ld_v1$zone == "MH_WHA" & ld_v1$year == 2019L & ld_v1$month == 4L & ld_v1$depth_label == "10m", , drop = FALSE]
day_log <- subset(wha_apr19_log, comparison_type == "same_day_9_11m_cast" & date == "2019-04-27")
month_log <- subset(wha_apr19_log, comparison_type == "zone_month_median")
km_res <- kaplan_meier_telemetry()

t23_ok <- sonde_mo == 154L && sonde_cells == 1386L && nrow(mf_v1) == 2052L &&
  nrow(lm_v1) == 378L && nrow(ld_v1) == 438L &&
  !anyDuplicated(lm_v1[c("site","depth_label","year","month")]) &&
  sum(lm_v1$site == "NearFarm" & lm_v1$depth_label == "10m") == 7L &&
  nrow(day_log) == 1L && nrow(month_log) == 1L &&
  abs(day_log$diff_logger_minus_profile_mgl + 4.675) < 1e-6 &&
  abs(month_log$diff_logger_minus_profile_mgl + 4.775) < 1e-6 &&
  abs(km_res$km_surv - 0.4338843) < 1e-4 && abs(km_res$km_se - 0.1162383) < 1e-4 &&
  abs(km_res$all_exits_survive - 0.56) < 1e-4 && abs(km_res$grant_imputation_surv - 0.44) < 1e-4 &&
  abs(km_res$in_array_surv - 0.3888889) < 1e-4 && abs(km_res$implied_excess_mort_km - 0.3861963) < 1e-3

add_res(assert_check(
  "T23", "Aug 2024 sonde 154/154, logger diagnostics & Moreno Table 2 KM", t23_ok,
  sprintf("sonde=%d/154 (%d cells), day=%.3f, month=%.3f mg/L, KM=%.4f +/- %.4f (exc=%.4f)",
          sonde_mo, sonde_cells, day_log$diff_logger_minus_profile_mgl, month_log$diff_logger_minus_profile_mgl,
          km_res$km_surv, km_res$km_se, km_res$implied_excess_mort_km),
  "154 mo / 1386 cells, logger diff >3 mg/L, KM=0.4339 +/- 0.1162", "exact / 1e-3",
  "Direct sonde %sat, 2019 WHA logger vs cast divergence, and individual KM survival reproduced cleanly"
))

# ---------------------------------------------------------------------------
# T24: Phase 3C.1 five implementation defect regressions (native H, 2D depth, VBGF selectivity)
# ---------------------------------------------------------------------------
init_h <- build_seasonal_initial_state(600L, sched_op, 7L, include_eggs_in_population = TRUE)$population
h_ends <- vapply(c(0.30, 0.55, 0.70), function(H_val) {
  m_h <- build_seasonal_native_model(bundle, sched_op, n_years = 2L, init_pop = init_h,
                                     enable_survey = FALSE, overrides = list(egg_hatch_surv_benign = H_val))
  r_h <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m_h, n_runs = 2L, seed = 321L))
  mean(r_h$census$n_alive[r_h$census$phase == "interval" & r_h$census$time == 23L])
}, numeric(1L))
h_mono_ok <- (h_ends[2L] > h_ends[1L]) && (h_ends[3L] > h_ends[2L])

st2d_nat <- build_seasonal_initial_state(bundle$params$n0_2014_free_swimming, sched_op, 7L, deep_share = 0.20, include_eggs_in_population = TRUE)$population
st2d_glob <- build_seasonal_initial_state(bundle$params$n0_2014_free_swimming, sched_op, 7L, deep_share = 0.20, include_eggs_in_population = FALSE)$capsules
em_nat <- st2d_nat$stage == "egg"
z_sh_nat <- tapply(st2d_nat$depth_stratum[em_nat] == ">15m", st2d_nat$patch[em_nat], mean)
z_sh_glob <- tapply(st2d_glob$depth_stratum == ">15m", st2d_glob$patch, mean)
z_bal_ok <- max(abs(c(z_sh_nat, z_sh_glob) - 0.20)) < 0.02

# Unified monthly VBGF survey selectivity test (zero mean discrepancy across global vs native fish vector)
sel_mlt <- build_monthly_life_table(sched_op, incubation_months = 7L)
p_n_test <- init_h
fs_mask <- p_n_test$stage == "free_swimming"
p_n_test$tl_mm <- ifelse(
  fs_mask,
  .compute_monthly_tl_vec(p_n_test$sex, p_n_test$age - 7L, sched_op),
  0.0
)
p_juv_g <- stats::plogis(bundle$params$cpue_selectivity_slope * (.compute_monthly_tl_vec(p_n_test$sex[fs_mask], p_n_test$age[fs_mask] - 7L, sched_op) - bundle$params$cpue_selectivity_l50_mm))
p_juv_n <- stats::plogis(bundle$params$cpue_selectivity_slope * (p_n_test$tl_mm[fs_mask] - bundle$params$cpue_selectivity_l50_mm))
sel_parity_ok <- max(abs(p_juv_g - p_juv_n)) < 1e-12

t24_ok <- h_mono_ok && z_bal_ok && sel_parity_ok
add_res(assert_check(
  "T24", "Phase 3C.1 defect regressions: native H, 2D zone-depth & monthly TL", t24_ok,
  sprintf("native_H_ends=(%.1f, %.1f, %.1f), max_zone_depth_err=%.4f, sel_diff=%.1e",
          h_ends[1], h_ends[2], h_ends[3], max(abs(c(z_sh_nat, z_sh_glob) - 0.20)), max(abs(p_juv_g - p_juv_n))),
  "strict H monotonicity, zone deep shares within 0.02 of 0.20, zero selectivity mismatch", "<0.02 / <1e-12",
  "Native H override propagates into trajectory, 2D stratified initialization balances zones, and survey TL uses unified monthly VBGF"
))

# ---------------------------------------------------------------------------
# T25: Monthly vs seasonal Aug 2022-Feb 2023 hatch exposure & V1 growth parity
# ---------------------------------------------------------------------------
v1_frc <- load_v1_monthly_forcing()
hatch_cmp <- compute_cohort_monthly_vs_seasonal_hatch(v1_frc, bundle$params)
v1_frc_ben <- v1_frc; v1_frc_ben$gillnet_mort_annual[] <- 0.0
ctx_ben <- .build_v1_static_context(bundle, v1_frc_ben)
sim_ben <- simulate_v1_monthly_trajectory(ctx_ben, "H0", c(log_n2005 = log(1500), log_q0 = log(0.00018)))
v1_lam_eff <- (sim_ben$pred_cpue_rate[2L] / sim_ben$pred_cpue_rate[1L])^(1 / 7)
v1_lam_lt <- ctx_ben$mlt$life_table$lambda^12
t25_ok <- abs(hatch_cmp$cum_surv_monthly - 0.408) < 0.02 &&
  abs(hatch_cmp$cum_surv_seasonal - 0.536) < 0.02 &&
  (hatch_cmp$cum_surv_seasonal - hatch_cmp$cum_surv_monthly) > 0.10 &&
  abs(v1_lam_eff - v1_lam_lt) < 1e-4

add_res(assert_check(
  "T25", "Monthly vs seasonal WHA hatch exposure & V1 trajectory growth parity", t25_ok,
  sprintf("hatch_mo=%.4f vs seas=%.4f (diff=+%.4f); V1_lam=%.6f vs mlt=%.6f (diff=%.1e)",
          hatch_cmp$cum_surv_monthly, hatch_cmp$cum_surv_seasonal,
          hatch_cmp$cum_surv_seasonal - hatch_cmp$cum_surv_monthly,
          v1_lam_eff, v1_lam_lt, abs(v1_lam_eff - v1_lam_lt)),
  "monthly ~0.408 vs seasonal ~0.536, V1 lambda match <1e-4", "<0.02 / 1e-4",
  "Monthly hypoxia dips drive ~12.8 pp lower hatch survival than seasonal medians; V1 stepping matches OpenPVA life-table growth"
))

# ---------------------------------------------------------------------------
# T26-T28 run from the tracked inputs. These tests need no saved synthetic
# results. Failed invariants stop the process before a pass can be recorded.
ctx_v1 <- .build_v1_static_context(bundle, v1_frc)
for (check in list(
  list("T26", "Likelihood, forecast isolation and refit bootstrap", v1_check_inference),
  list("T27", "Length, site, calendar, telemetry and CKMR inputs", v1_check_sources),
  list("T28", "Forced capsule and marked adult accounting", v1_check_projection)
)) {
  detail <- check[[3L]](ctx_v1)
  add_res(assert_check(check[[1L]], check[[2L]], is.character(detail) && nzchar(detail),
                       detail, "All executable assertions hold", "see scripts/check_v1.R",
                       "Clean-checkout check. Scientific calibration is reported separately."))
}

# Write artifacts for reporting
summary_df <- do.call(rbind, results)
utils::write.csv(summary_df, "outputs/v0/v0-test-results.csv", row.names = FALSE)

contrasts_df <- do.call(rbind, lapply(list(c_ref, c_e45_prop, c_e45_neo, c_c_prop, c_c_neo), function(x) {
  data.frame(
    regime = x$label, s1_s3 = x$S1_S3,
    det_egg_4f = x$det_egg, det_rel_4f = x$det_rel,
    ibm_egg_4f = x$ibm_egg, ibm_egg_mcse = x$mcse_egg,
    ibm_rel_4f = x$ibm_rel, ibm_rel_mcse = x$mcse_rel,
    stringsAsFactors = FALSE
  )
}))
utils::write.csv(contrasts_df, "outputs/v0/v0-reversal-contrasts.csv", row.names = FALSE)

lc_ann <- OpenPVA::describe_lifecycle(m_ann_full)
lc_sea <- OpenPVA::describe_lifecycle(m_sea_full)
utils::write.csv(lc_ann, "outputs/v0/lifecycle-annual-steps.csv", row.names = FALSE)
utils::write.csv(lc_sea, "outputs/v0/lifecycle-seasonal-steps.csv", row.names = FALSE)

cat(sprintf("\nSummary: %d / %d checks PASSED.\n", sum(summary_df$passed), nrow(summary_df)))
if (!all(summary_df$passed)) {
  print(summary_df[!summary_df$passed, c("id", "name", "observed", "expected")])
  quit(status = 1L)
}
