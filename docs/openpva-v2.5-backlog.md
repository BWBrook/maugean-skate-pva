# OpenPVA `v2.5.0` Friction & Feature Backlog (Driven by Maugean Skate PVA)

This ledger is the explicit handoff contract between the **Maugean Skate Repo Agent** (`BWBrook/maugean-skate-pva`) and the **OpenPVA Director** (`BWBrook/OpenPVA`).

All entries were tested against **`OpenPVA v2.4.0` release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`** and **reassessed in Phase 3B (`T16`)** by benchmarking our custom global-capsule prototype (`R/model_seasonal.R`) directly against a 100% native monthly egg-stage implementation (`R/model_seasonal_native.R`). Harbour-specific physics (`O1–O4` DO dynamics, bathymetric strata, zone covariance) stay local in `R/`.

## Logging rules

Log an item here **only when real skate modelling proves it**—never speculate upfront. Separate:
- **Generalisable `OpenPVA` core/authoring candidate (`v2.5.0`):** A capability or ergonomic improvement that serves many conservation PVAs while respecting `OpenPVA`'s pure-base-R, zero-external-Imports, zero-hidden-state architecture.
- **Skate-specific local process (keep here in `R/`):** Species- or harbour-specific mechanics that belong naturally in a project-defined `pva_process()` / `step_process()`.

## Summary table through Phase 3C.3

| ID | Short title | Category | Priority | `v2.4.0` status | OpenPVA Director status |
|---|---|---|---|---|---|
| [`V25-01`](#v25-01--ergonomic-delayed-pre-recruit--egg-stage-abstraction) | Ergonomic delayed pre-recruit / egg-stage abstraction | `authoring` / `performance` | `medium` (reframed) | **Works natively in `v2.4.0`** (`R/model_seasonal_native.R`: `100%` `mother_id` & `pedigree = TRUE` preserved), though representing eggs inside `state$population` adds `~1.57×` agent load (`13,579` vs `8,658`) & `~2.0×` runtime (`24.66 s` vs `12.07 s` over `30` runs × `10` yr) | Pending triage |
| [`V25-02`](#v25-02--diagnostics--ergonomics-for-sub-annual-dt--1-and-incubation-delays) | Diagnostics & ergonomics for sub-annual `dt < 1` and incubation delays | `diagnostics` | `low–medium` (downgraded) | **Native `life_table_metrics()` works to `~1e-14`** (`T16`) when expanded to monthly age + egg classes (`build_monthly_life_table()`); helper automation for `dt`-annualised $\lambda$ / birthday-gated `step_age()` would reduce boilerplate | Pending triage |
| [`V25-03`](#v25-03--strict-override-check-on-disabled-steps) | Strict override check on disabled steps | `authoring` | `closed` | **Closed — retain existing `v2.4.0` safeguard.** Silent ineffective overrides risk masking broken parameter wiring (`T13`); `NA` masking in ensemble tables is already supported | Closed (Keep safeguard) |
| [`V25-04`](#v25-04--formula-binding-for-dt-in-pva_model) | Formula binding for `dt` in `pva_model()` | `authoring` | `low` | Pass explicit numeric scalar `dt = 1 / 12` | Pending triage |
| [`V25-05`](#v25-05--plotpva_lifecycle-node-truncation-crossing-edges--step_assign-role-tag) | `plot.pva_lifecycle()` label truncation, crossing edges & `step_assign(role=...)` | `diagnostics` | `medium` | Hard `~10`-char truncation and overlapping crossing edge labels persist at `2100x1050`; `step_assign()` hardcodes `role = "management"` so biological maturation renders as `"Management"` | Pending triage |
| [`V25-06`](#v25-06--movement-matrices-that-change-during-a-run) | Movement matrices that change during a run | `authoring` | `low` | A native destination callback works. The matrix formula only accepts parameters | Pending triage |

---

## Backlog entries

### V25-01 — Ergonomic delayed pre-recruit / egg-stage abstraction

- **Category:** `authoring` / `performance`
- **Priority:** `medium` *(reframed in Phase 3B from `high` after native `v2.4.0` benchmark `T16`)*
- **Skate biological need:** Oviparous egg cases incubate ~7 months in immobile bathymetric strata independently of maternal death, then hatch into free-swimming neonates carrying maternal parentage (`mother_id`, `pedigree_F`).
- **Phase 3B native `v2.4.0` proof (`T16`):** Using native `stage = "egg"` inside `pva_population` with `age` in months, `step_age(1L)`, `step_dispersal(eligible = ~ stage == "free_swimming")`, and `step_assign(stage = "free_swimming", select = ~ stage == "egg" & age >= 7L)` in [`R/model_seasonal_native.R`](../R/model_seasonal_native.R) **works completely cleanly in `OpenPVA v2.4.0`**, retains `100%` of `mother_id` after dam removal, reconciles in `summarise_accounting()`, and runs `pedigree = TRUE` (`0.69 s` at `N0 = 400`, `3 yr`). The remaining cost is purely population inflation: including incubating eggs inside `state$population` raised peak living records from `8,658` to `13,579` and runtime from `12.07 s` to `24.66 s` (`30` runs × `10` yr), and eats into `max_dense_kinship = 2000L` capacity faster when `pedigree = TRUE`.
- **Why this generalises beyond Maugean skate:** Many fish, elasmobranch, reptile, amphibian, and seed-bank PVAs benefit from an ergonomic sugar (e.g., optional `stage` filtering on `step_census` defaults and kinship matrix sizing) or an optional pre-recruit buffer that avoids inflating `state$population` kinship matrices with high-mortality eggs.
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
```
- **Director triage note:** *(Compare native `stage = "egg"` pedigree overhead at full harbour `N` before prioritising any engine changes.)*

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
  2. `step_assign()` hardcodes `role = "management"`, causing biological individual state transitions (such as `maturation` or `egg_hatching`) to be misclassified under the `"Management"` legend/colour rather than allowing `role = "demography"`.
- **Minimal reproducible example (`reprex`):**
```r
m <- OpenPVA::pva_model(
  init = OpenPVA::pva_population(sex = "F", age = 5L), n_steps = 1L,
  fields = list(mature = FALSE)
) |>
  OpenPVA::step_assign(field = "mature", value = TRUE, eligible = ~ !mature, probability = 0.5, name = "biological_maturation")
lc <- OpenPVA::describe_lifecycle(m)
print(lc[, c("name", "role")]) # role is forced to "management"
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
