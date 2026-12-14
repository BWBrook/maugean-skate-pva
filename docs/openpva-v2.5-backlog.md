# OpenPVA `v2.5.0` Friction & Feature Backlog (Driven by Maugean Skate PVA)

This ledger is the explicit handoff contract between the **Maugean Skate Repo Agent** (`BWBrook/maugean-skate-pva`) and the **OpenPVA Director** (`BWBrook/OpenPVA`).

All entries below were **empirically proved against `OpenPVA v2.4.0` release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`** during Phase 3A `V0` prototyping and verification (`12/12` checks passing). Harbour-specific physics (`O1–O4` DO dynamics, bathymetric strata, zone covariance) remain local in `R/` and are excluded here.

## Logging rules

Log an item here **only when real skate modelling proves it**—never speculate upfront. Separate:
- **Generalisable `OpenPVA` core/authoring candidate (`v2.5.0`):** A capability or ergonomic improvement that serves many conservation PVAs (elasmobranchs, estuarine/marine species, multi-zone metapopulations, environmental time series, stage/size dynamics, monitoring/MSE) while respecting `OpenPVA`'s pure-base-R, zero-external-Imports, zero-hidden-state architecture.
- **Skate-specific local process (keep here in `R/`):** Species- or harbour-specific mechanics that belong naturally in a project-defined `pva_process()` / `step_process()` and should **not** bloat `OpenPVA`.

## Summary table

| ID | Short title | Category | Priority | `v2.4.0` workaround status | OpenPVA Director status |
|---|---|---|---|---|---|
| [`V25-01`](#v25-01--native-delayed-pre-recruit--immobile-egg-capsule-stage) | Native delayed pre-recruit / immobile egg-capsule stage | `engine` | `high` | Implemented in `R/model_seasonal.R` via `state$globals$capsules` + paired `pva_process()` modules | Pending triage |
| [`V25-02`](#v25-02--sub-annual-dt-aware-ageing-and-delay-enabled-life-table-metrics) | Sub-annual `dt`-aware ageing & delay-enabled `life_table_metrics()` | `diagnostics` | `high` | Implemented in `R/model_seasonal.R` (`age_months` + `monthly_age_maturation`) and `R/diagnostics.R` (`exact_renewal_lambda()`) | Pending triage |
| [`V25-03`](#v25-03--allow-overrides-on-parameters-of-disabled-steps-or-ignore-inactive-parameters) | Overrides rejected for parameters used only by disabled steps | `authoring` | `medium` | Masked inactive action params manually when calling `compile_scenario()` in `scripts/run_v0_verification.R` (`T12`) | Pending triage |
| [`V25-04`](#v25-04--formula-binding-for-dt-in-pva_model) | Formula binding for `dt` in `pva_model()` | `authoring` | `low` | Passed numeric scalar outside parameter-evidence binding in `R/model_annual.R` and `R/model_seasonal.R` | Pending triage |
| [`V25-05`](#v25-05--plotpva_lifecycle-node-label-truncation-and-crossing-edge-overlaps) | `plot.pva_lifecycle()` node label truncation and crossing edge-label overlaps | `diagnostics` | `low` | Rendered at `2100x1050` in `scripts/run_v0_verification.R` + documented full names in step CSVs | Pending triage |

---

## Backlog entries

### V25-01 — Native delayed pre-recruit / immobile egg-capsule stage

- **Category:** `engine`
- **Priority:** `high`
- **Skate biological need:** Oviparous Maugean skate embryos incubate ~7 months inside immobile benthic egg cases that survive/die from local stratum hypoxia independently of maternal survival (`T09`, `T04`).
- **Current `OpenPVA v2.4.0` workaround:** Store incubating capsules in `state$globals$capsules` (tracking `dam_id`, `patch_id`, `depth_stratum`, `elapsed_months`, `lay_time`) and coordinate two custom `pva_process()` modules in `R/model_seasonal.R` (`oviposition` + `capsule_incubation_hatch`) using `add_individuals()` + `pva_events("birth", ...)` upon hatch so `summarise_accounting()` reconciles strictly (`T10`).
- **Why this generalises beyond Maugean skate:** Serves any oviparous marine/freshwater fish, reptile, amphibian, invertebrate, or seed-bank plant PVA where dormant/incubating stages experience local environmental exposure across steps without inheriting adult dispersal or maternal fate.
- **Minimal reproducible example (`reprex`):**
```r
# step_reproduction() creates free-swimming individuals at the current step only;
# removing breeding adults at t = 0 prevents delayed births at t = 1 without custom globals.
m <- OpenPVA::pva_model(init = OpenPVA::pva_population(sex = "F", age = 5L), n_steps = 2L) |>
  OpenPVA::step_remove(probability = 1, eligible = ~ sex == "F", when = ~ time == 0L) |>
  OpenPVA::step_reproduction(
    breeding_probability = ~ ifelse(sex == "F", 1, 0),
    litter_size = OpenPVA::litter_poisson(10),
    offspring_sex = OpenPVA::offspring_sex_bernoulli(0.5)
  ) |>
  OpenPVA::step_census()
res <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m, n_runs = 1L, seed = 1L))
print(res$census[, c("phase", "time", "n_alive")])
```
- **Director triage note:** *(filled by OpenPVA Director / Barry during `v2.5.0` scoping)*

### V25-02 — Sub-annual `dt`-aware ageing and delay-enabled `life_table_metrics()`

- **Category:** `diagnostics`
- **Priority:** `high`
- **Skate biological need:** Seasonal mechanistic prototype operates on `dt = 1/12 yr` with birthday maturation (`12` months) and a 7-month incubation delay (`T04`, exact Euler–Lotka $\lambda = 1.09765$, $R_0 = 1.97429$).
- **Current `OpenPVA v2.4.0` workaround:** Maintain integer `age_months` alongside `age` via custom `monthly_age_maturation` process in `R/model_seasonal.R` and implement local `exact_renewal_lambda()` + `build_seasonal_initial_state()` in `R/diagnostics.R` and `R/parameters.R`.
- **Why this generalises beyond Maugean skate:** Any seasonal or monthly PVA (`dt < 1`) for seasonal breeders or multi-month incubation/gestation species encounters integer-only `step_age(increment >= 1L)` and annual-unit `life_table_metrics()` assumptions.
- **Minimal reproducible example (`reprex`):**
```r
# Observed in OpenPVA 2.4.0:
m <- OpenPVA::pva_model(init = OpenPVA::pva_population(sex = "F", age = 1), n_steps = 1L, dt = 1/12)
try(OpenPVA::step_age(m, increment = 1/12) |> OpenPVA::compile_scenario())
# Error : step 1 'age': increment must be one whole number >= 1
# life_table_metrics() also ignores dt and incubation delay tau:
OpenPVA::life_table_metrics(c(0.6, 0.7, 0), c(0, 1.5, 2.0), plus_group = FALSE)[c("lambda", "R0")]
```
- **Director triage note:** *(filled by OpenPVA Director / Barry during `v2.5.0` scoping)*

### V25-03 — Overrides rejected for parameters used only by disabled steps

- **Category:** `authoring`
- **Priority:** `medium`
- **Skate biological need:** Null-action parity checks (`T12`) and management design tables (`A0–A17`) naturally carry zero/baseline parameter values (e.g., `captive_release_annual_n = 0L`) alongside step toggles (`enable_release = FALSE`).
- **Current `OpenPVA v2.4.0` workaround:** Omit `captive_release_annual_n` from `overrides` whenever `enable_release = FALSE` in `scripts/run_v0_verification.R`.
- **Why this generalises beyond Maugean skate:** Multi-action ensemble design data frames in `run_pva_ensemble()` routinely hold action intensity columns across factorial scenarios where some actions are toggled off; raising a compile error for a matching no-op or toggled-off override forces fragile column-masking boilerplate.
- **Minimal reproducible example (`reprex`):**
```r
m <- OpenPVA::pva_model(
  params = list(releases = FALSE, release_n = 40L),
  init = OpenPVA::pva_population(sex = c("F", "M"), age = c(2L, 2L)), n_steps = 1L
) |>
  OpenPVA::step_introduce(count = ~release_n, fields = list(sex = "F", age = 1L), enabled = ~releases) |>
  OpenPVA::step_census()
try(OpenPVA::compile_scenario(m, overrides = list(releases = FALSE, release_n = 0L)))
# Error : override 'release_n' has no effect: it is used only by the disabled step 1 'introduction'; drop the override or enable the step
```
- **Director triage note:** *(filled by OpenPVA Director / Barry during `v2.5.0` scoping)*

### V25-04 — Formula binding for `dt` in `pva_model()`

- **Category:** `authoring`
- **Priority:** `low`
- **Skate biological need:** Bind `dt` directly from `data/parameter-evidence.csv` (`dt_years`) inside `pva_model()` rather than passing an unbound literal.
- **Current `OpenPVA v2.4.0` workaround:** Pass explicit numeric scalar `dt = 1.0` / `dt = 1 / 12` in `R/model_annual.R` and `R/model_seasonal.R`.
- **Why this generalises beyond Maugean skate:** Keeps all model metadata in the evidence table rather than splitting `dt` outside `params` (consistent with `when` and other model settings supporting formulas/parameter references).
- **Minimal reproducible example (`reprex`):**
```r
try(OpenPVA::pva_model(
  params = list(dt_years = 1/12),
  init = OpenPVA::pva_population(sex = "F", age = 1L),
  n_steps = 1L,
  dt = ~dt_years
))
# Error : dt must be one positive number
```
- **Director triage note:** *(filled by OpenPVA Director / Barry during `v2.5.0` scoping)*

### V25-05 — `plot.pva_lifecycle()` node label truncation and crossing edge-label overlaps

- **Category:** `diagnostics`
- **Priority:** `low`
- **Skate biological need:** Generate publication/report-ready lifecycle flow diagrams (`T12`) for the 11-step annual model and 9-step seasonal capsule model directly from `plot(model)`.
- **Current `OpenPVA v2.4.0` workaround:** Export at `2100x1050` resolution (`scripts/run_v0_verification.R`) so box headers stay separated, and tabulate untruncated step names alongside diagrams in `docs/evidence/v0-verification-report.md`.
- **Why this generalises beyond Maugean skate:** Real conservation models commonly have 9–14 steps with descriptive names (`>12` chars) and multiple feedback/observation edges (`capsules`, `patch_id`, `catastrophe_event`); hard ~10-char box label truncation persists regardless of device width, and crossing diagonal/bottom global-state edge labels overlap in base-graphics rendering.
- **Minimal reproducible example (`reprex`):**
```r
m <- OpenPVA::pva_model(init = OpenPVA::pva_population(sex = "F", age = 5L), n_steps = 1L)
for (i in 1:10) m <- OpenPVA::step_census(m, name = paste0("long_stage_label_", i))
lc <- OpenPVA::describe_lifecycle(m)
cat("nrow(lc) =", nrow(lc), "max nchar(name) =", max(nchar(lc$name)), "\n")
# Inspecting plot(m) shows ~10-char box truncation and overlapping crossing edge labels.
```
- **Director triage note:** *(filled by OpenPVA Director / Barry during `v2.5.0` scoping)*
