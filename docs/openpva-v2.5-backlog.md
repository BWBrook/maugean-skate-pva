# OpenPVA feedback from the Maugean skate PVA

*16 December 2026 · Suggestions for v2.5 based on the [v2.4.0 release](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2)*

## Suggested order for the engine team

1. **Distinguish intervals from elapsed time** in summaries and plot labels (V25-07). Twelve monthly intervals currently end at “Year 12”. Keep the existing interval indices for compatibility.
2. **Qualify the density example** (V25-08). In a delayed life cycle, feeding annual growth into a multiplier on fertility can leave substantial growth at capacity. A short worked example and a regression test would help. Both multiplier formulas work as specified.
3. **Document the working movement callback** (V25-06). The high-level interface already supports varying the matrix each month. Consider an explicit biological role for `step_assign()` (V25-05) before further figure layout work.

The [standalone R script](../scripts/check_openpva_feedback.R) reproduces all three numerical examples with OpenPVA alone. Download it and run `Rscript --vanilla check_openpva_feedback.R`. Its assertions describe v2.4.0. They are separate from the skate model's acceptance tests.

Retain the disabled-step override safeguard. Monthly life tables, incubation, parent identifiers and changing destinations work with existing primitives. Defer a new egg API until there is a measured pedigree bottleneck at realistic scale. Harbour dynamics, survey inference and exposure definitions stay in the species project.

## Logging rules

Log an item here **only when real skate modelling proves it**—never speculate upfront. Separate:
- **Generalisable `OpenPVA` core/authoring candidate (`v2.5.0`):** A capability or ergonomic improvement that serves many conservation PVAs while respecting `OpenPVA`'s pure-base-R, zero-external-Imports, zero-hidden-state architecture.
- **Skate-specific local process (keep here in `R/`):** Species- or harbour-specific mechanics that belong naturally in a project-defined `pva_process()` / `step_process()`.

## Summary table through Phase 3C.3

| ID | Short title | Category | Priority | `v2.4.0` status | OpenPVA Director status |
|---|---|---|---|---|---|
| [`V25-01`](#v25-01--ergonomic-delayed-pre-recruit--egg-stage-abstraction) | Delayed recruitment and egg stages | `authoring` / `performance` | `medium`, pending profiling | Native eggs retain maternal identifiers. Pedigree recording passed a small test. Full-scale timings used pedigree off | Pending triage |
| [`V25-02`](#v25-02--diagnostics--ergonomics-for-sub-annual-dt--1-and-incubation-delays) | Diagnostics & ergonomics for sub-annual `dt < 1` and incubation delays | `diagnostics` | `low–medium` (downgraded) | **Native `life_table_metrics()` works to `~1e-14`** (`T16`) when expanded to monthly age + egg classes (`build_monthly_life_table()`); helper automation for `dt`-annualised $\lambda$ / birthday-gated `step_age()` would reduce boilerplate | Pending triage |
| [`V25-03`](#v25-03--strict-override-check-on-disabled-steps) | Strict override check on disabled steps | `authoring` | `closed` | **Closed — retain existing `v2.4.0` safeguard.** Silent ineffective overrides risk masking broken parameter wiring (`T13`); `NA` masking in ensemble tables is already supported | Closed (Keep safeguard) |
| [`V25-04`](#v25-04--formula-binding-for-dt-in-pva_model) | Formula binding for `dt` in `pva_model()` | `authoring` | `low` | Pass explicit numeric scalar `dt = 1 / 12` | Pending triage |
| [`V25-05`](#v25-05--plotpva_lifecycle-node-truncation-crossing-edges--step_assign-role-tag) | Lifecycle layout and `step_assign(role=...)` | `diagnostics` | `medium` | Maturation renders as management. Several long labels truncate or overlap in the skate model | Pending triage |
| [`V25-06`](#v25-06--movement-matrices-that-change-during-a-run) | Movement matrices that change during a run | `authoring` | `low` | A native destination callback works. The matrix formula only accepts parameters | Pending triage |
| [`V25-07`](#v25-07--time-units-in-reports) | Time units in reports | `diagnostics` | `high` | Monthly steps appear as years | Pending triage |
| [`V25-08`](#v25-08--density-feedback-in-structured-populations) | Density feedback in structured populations | `documentation` | `high` | At capacity the affected rate is divided by `growth`. Population replacement depends on where that rate enters the life cycle | Pending triage |

---

## Backlog entries

### V25-01 — Ergonomic delayed pre-recruit / egg-stage abstraction

- **Category:** `authoring` / `performance`
- **Priority:** `medium` *(reframed in Phase 3B from `high` after native `v2.4.0` benchmark `T16`)*
- **Skate biological need:** Oviparous egg cases incubate ~7 months in immobile bathymetric strata independently of maternal death, then hatch into free-swimming neonates carrying maternal parentage (`mother_id`, `pedigree_F`).
- **Phase 3B native test (T16).** The [native monthly example](../R/model_seasonal_native.R) uses `stage = "egg"`, age in months and `step_assign()` to hatch individuals. It retained maternal identifiers after dam removal and reconciled counts. The separate pedigree smoke test comprised two three-year runs starting with 400 free swimmers. In the [ten-year comparison](evidence/v0-verification-report.md) starting at 3,177 free swimmers, both implementations ran with pedigree tracking off. The native implementation peaked at 13,579 living agents including eggs and took 24.66 seconds for 30 runs. The custom one peaked at 8,658 living agents with eggs held separately and took 12.07 seconds. The programs differ in several ways. These timings cannot isolate the cost of an egg record or predict pedigree scaling.
- **General use.** Eggs, diapause and seed banks can remain viable when a census of mobile or adult animals reaches zero. Show stage-specific metrics and distinguish a first threshold crossing from irreversible extinction. Only consider a separate buffer after profiling parentage and kinship at scale.
- **Minimal reproducible example (`reprex`):**
```r
# Native v2.4.0 egg-stage lifecycle retains mother_id cleanly; eggs count toward N & kinship size:
pop <- OpenPVA::pva_population(
  sex = c("F"), age = c(90L), stage = c("free_swimming"), mature = TRUE
)
m <- OpenPVA::pva_model(
  init = pop, n_steps = 8L, dt = 1/12, pedigree = TRUE, fields = list(stage = "free_swimming")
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
res <- OpenPVA::run_scenario(OpenPVA::compile_scenario(m, n_runs = 1L, seed = 1L))
tail(res$census, 2)
summarise <- OpenPVA::summarise_pva(res, metric = "n_fs", threshold = 1)
summarise[c("p_ever_below", "p_below_at_horizon")]  # 1, 0 with this seed
```
- **Suggested next check.** Profile pedigree storage and runtime separately from ordinary population size. Preserve stage-specific counts, parent identifiers and cohort reconciliation in any alternative implementation.

### V25-02 — Diagnostics & ergonomics for sub-annual `dt < 1` and incubation delays

- **Category:** `diagnostics`
- **Priority:** `low–medium` *(downgraded in Phase 3B after verifying `OpenPVA::life_table_metrics()` matches `1.106851` and `1.097646` to `~1e-14` via monthly class expansion in `T16`)*
- **Skate biological need:** Sub-annual seasonal clocks (`dt = 1/12 yr`) with 7-month incubation require annualised growth (`lambda_month^12`) and birthday-gated maturation (`(age - tau) %% 12 == 0`).
- **Current `OpenPVA v2.4.0` solution:** Native `OpenPVA::life_table_metrics()` applied to the `(tau + 12*max_age + 1)` monthly vector generated by `build_monthly_life_table()` in [`R/parameters.R`](../R/parameters.R) matches analytical Euler–Lotka $\lambda$ to `2.7e-14` (`tau = 0`) and `1.1e-14` (`tau = 7`), with annualised $\lambda = \lambda_{\text{step}}^{1/\Delta t}$. Adding a `dt` parameter (or automatic $\lambda^{1/dt}$ summary) and `age` unit helper to `life_table_metrics()` / `describe_model()` would remain purely ergonomic.
- **Minimal reproducible example (`reprex`):**
```r
# Native OpenPVA::life_table_metrics() works on monthly + egg classes and needs ^12 scaling:
lt <- OpenPVA::life_table_metrics(c(rep(0.55^(1/7), 7), rep(0.7^(1/12), 24), 0),
                                  c(rep(0, 19), 5.0, rep(0, 12)), plus_group = FALSE)
c(step_lambda = lt$lambda, annual_lambda = lt$lambda^12, R0 = lt$R0)
```
- **Director triage note:** *(Optional convenience enhancement in `life_table_metrics()` / `describe_model()`.)*

### V25-03 — Strict override check on disabled steps

- **Category:** `authoring`
- **Priority:** `closed` *(retained safeguard after `V0.1` parameter-binding audit `T13`)*
- **Resolution:** Phase 3B demonstrated how dangerous silent ineffective overrides are: `OpenPVA v2.4.0`'s strict check (rejecting overrides to parameters referenced only by `enabled = FALSE` steps) catches broken parameter wiring immediately. Ensemble tables already document `NA` for inactive cells, so **no change to `OpenPVA` is requested**.

### V25-04 — Formula binding for `dt` in `pva_model()`

- **Category:** `authoring`
- **Priority:** `low`
- **Skate biological need:** Bind `dt` directly from `data/parameter-evidence.csv` (`dt_years`) inside `pva_model()`.
- **Current `OpenPVA v2.4.0` workaround:** Pass explicit numeric scalar `dt = 1.0` / `dt = 1 / 12` in [`R/model_annual.R`](../R/model_annual.R) and [`R/model_seasonal.R`](../R/model_seasonal.R).
- **Minimal reproducible example (`reprex`):**
```r
try(OpenPVA::pva_model(
  params = list(dt_years = 1/12),
  init = OpenPVA::pva_population(sex = "F", age = 1L), n_steps = 1L, dt = ~dt_years
))
# Error : dt must be one positive number
```

### V25-05 — `plot.pva_lifecycle()` node truncation, crossing edges & `step_assign(role=...)`

- **Category:** `diagnostics`
- **Priority:** `medium`
- **Skate biological need:** Generate readable, accurately categorised publication lifecycle diagrams from `plot(model)` (`T12`) for 9–11 step annual and seasonal models.
- **Verified findings:**
  1. Node labels truncate at `~10` characters (`harbour_...`, `monthly_sur...`, `capsule_inc...`) regardless of PNG width (`2100x1050`), and crossing global/state edge labels collide in the seasonal diagram (`docs/figures/lifecycle-seasonal.png`);
  2. `step_assign()` has no explicit role argument. Role inference falls back to management for the biological maturation example below. A demography override would make the legend meaningful.
- **Minimal reproducible example (`reprex`):**
```r
m <- OpenPVA::pva_model(
  init = OpenPVA::pva_population(sex = "F", age = 5L), n_steps = 1L,
  fields = list(mature = FALSE)
) |>
  OpenPVA::step_assign(field = "mature", value = TRUE, eligible = ~ !mature, probability = 0.5, name = "biological_maturation")
lc <- OpenPVA::describe_lifecycle(m)
print(lc[, c("name", "role")]) # biological_maturation is reported as management
```
- **Director triage note:** *(Add optional `role` argument to `step_assign()` and improve node-width / edge-label deconfliction in `plot.pva_lifecycle()`.)*


### V25-06 — Movement matrices that change during a run

**Low priority, authoring.** An environmental process sets the current month's destination probabilities. This is useful for seasonal migration or changing habitat quality. The HM [individual replay](evidence/v1-handoff/README.md) needs a different matrix between steps for the same run. OpenPVA v2.4.0 resolves a transition formula at build time. This short example fails consistently in [the transfer tests](../scripts/check_v1_handoff.R).

```r
Z <- c("A", "B")
P <- matrix(c(0.8, 0.2, 0.1, 0.9), 2, byrow = TRUE,
            dimnames = list(Z, Z))
m <- OpenPVA::pva_model(
  init = OpenPVA::pva_population(sex = "F", age = 1L, patch_id = "A"),
  fields = list(patch_id = "A"), globals = list(P = P), n_steps = 1L
) |>
  OpenPVA::step_dispersal(transition = ~P, field = "patch_id")
OpenPVA::compile_scenario(m, n_runs = 1L, seed = 123L)
# ~P must depend on parameters only, because it is needed when the model is built
```

The [working implementation](../R/v1_handoff.R) uses `step_process(dispersal_process(destination = ..., requires = "globals.transition"))`. Its callback looks up the origin row and samples the destination at run time. This preserves native dispersal accounting. A documented example of this pattern could suffice. If a general helper is added, keep compile-time checks for static matrices and validate patch labels and probabilities for each newly supplied matrix.

The shorter [two-patch example](../scripts/check_openpva_feedback.R) also works with `step_dispersal(destination = ..., requires = "globals.P", uses = character())`. An environmental step supplies two matrices in succession. The animal goes A → B → A with complete accounting. The [study replay](evidence/v1-handoff/README.md) exercised three zones with oxygen-dependent movement among the cases.

### V25-07 — Time units in reports

**High priority for reporting.** The skate simulator uses `dt = 1/12` year. The interval counter and model events work correctly. The [summary implementation](https://github.com/BWBrook/OpenPVA/blob/4ae7f5826da440ee93c8c9100be5cf17fef25bf2/R/ensemble.R) calls the initial census year zero and assigns `time + 1` to subsequent censuses. The [plots](https://github.com/BWBrook/OpenPVA/blob/4ae7f5826da440ee93c8c9100be5cf17fef25bf2/R/plot.R) label that axis “Year” for trajectory, risk and accounting.

```r
library(OpenPVA)
m <- pva_model(init = pva_population(sex = c("F", "M"), age = c(0L, 0L)),
               n_steps = 12L, dt = 1/12) |>
  step_remove(count = 1L, when = ~time == 5L) |>
  step_census()
fit <- run_scenario(compile_scenario(m, n_runs = 2L, seed = 81L))
range(summarise_trajectory(fit)$year)  # 0, 12
summarise_pva(fit, threshold = 2)[c("horizon", "time_to_threshold_mean")]  # 12, 6
plot(fit, type = "risk", threshold = 2)
```

**Current workaround.** Interpret the numbers as interval counts. Our [growth diagnostic](../R/diagnostics.R) multiplies interval endpoints by `dt_years`. At the end-of-interval census above, elapsed years are 1 at the horizon and 0.5 when the threshold is first crossed.

**Suggested contract.** Keep indices, event timing and probabilities unchanged. Use a neutral axis label such as “Interval” where years are unspecified. Offer elapsed time from the full run using `dt` for endpoints, crossing summaries and their time-scale uncertainties. A bare census table may lack `dt`. Require it for conversion or return intervals only. Document the convention for within-interval censuses. Test `dt` of 1, 1/2 and 1/12 with and without the initial census. The [example](../scripts/check_openpva_feedback.R) covers all six combinations.

### V25-08 — Density feedback in structured populations

**High priority for documentation.** The [density help topic](https://github.com/BWBrook/OpenPVA/blob/4ae7f5826da440ee93c8c9100be5cf17fef25bf2/man/density_multipliers.Rd) suggests a zero growth condition at capacity. Both Beverton–Holt and Ricker multipliers correctly return `1/growth` there. The affected vital rate determines how this translates to population growth.

```r
library(OpenPVA)
pulse <- function(d) life_table_metrics(c(1, 1, 0), c(0, 0, 4 * d),
                                        timing = "post_breeding", plus_group = FALSE)
x <- pulse(1)                        # four daughters at age two, lambda = 2
at_K <- function(g) pulse(beverton_holt_multiplier(100, 100, g))$lambda
c(annual = at_K(x$lambda), lifetime = at_K(x$R0))  # sqrt(2), 1
```

**Current workaround and suggested example.** With a common multiplier on all fertility, lifetime daughters scale linearly. Use `growth = R0` when `R0 > 1` for a replacement point at capacity. The [monthly skate example](evidence/replacement.md) gives annualised growth factors at capacity of 1.08340 with `growth = lambda_annual` and 1.00000 with `growth = R0`. These are eigenvalues at fixed density. More complex feedback needs its own calibration. For example, if every breeder must pass two affected survival transitions, applying the same factor to each squares its effect. Qualify the help text in `scripts/rd_topics.R` and include a delayed-reproduction test for both curves. No change to either formula is needed.
