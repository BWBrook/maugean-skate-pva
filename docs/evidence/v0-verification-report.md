# Phase 3A `V0` Verification Report — Annual & Seasonal Maugean Skate PVA Prototypes

*Verified: 14 December 2026 | Engine: [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`) | R `4.6.2`*

> **Phase 3A Scope Summary:** `V0` demonstrates that the core biological machinery works cleanly across both the annual demographic benchmark (`dt = 1 yr`) and the seasonal mechanistic egg-capsule prototype (`dt = 1/12 yr` across Austral Warm `Nov–Apr` / Cool `May–Oct`), incorporating all five independent-adviser corrections. Value of Information (`EVPI`/`EVSI`) and active-adaptive MSE controllers remain deferred to later Phase 3 stages until simpler management comparisons are credible.

---

## 1. Executable Acceptance Suite (`T01–T12`)

Run cleanly from the repository root via:

```bash
Rscript scripts/run_v0_verification.R
```

All **12 / 12** checks PASSED:

| ID | Test | Status | Observed | Expected / Target | Tolerance |
|---|---|---|---|---|---|
| **`T01`** | Engine provenance & data validation | **PASS** | `OpenPVA=2.4.0`, `.check_rate_coverage=TRUE`, `params=59`, `rates=28` | Release `v2.4.0` (`4ae7f58`) API + all 12 rate cols valid | exact |
| **`T02`** | Benign, operational & longevity benchmarks | **PASS** | Benign `2.32270/1.13512`, Op `1.97429/1.10685`, age-5 `8.415`, cap `1.0976/1.1094`, $M_{CY}$ `1.0624/1.1381` | Benign `2.32270/1.13512`, Op `1.97429/1.10685`, age-5 `8.415`, cap `1.0976/1.1094`, $M_{CY}$ `1.0624/1.1381` | `1e-4 / 5e-4` |
| **`T03`** | Grant (2023) historical & corrected parity | **PASS** | Hist `1.27444/1.02797`, Collapsed `1.86549/1.09857` | Hist `1.27444/1.02797`, Collapsed `1.86549/1.09857` | `1e-4` |
| **`T04`** | Corrected dual-clock parity (`0-mo` & `7-mo`) | **PASS** | `ann_r = 0.10300 (±0.00117)`, `sea0_r = 0.10152 (±0.00090)`, `sea7_r = 0.09441 (±0.00080)` | `ann/sea0 = 0.10152`, `sea7 = 0.09317` ($\lambda = 1.09765$, $R_0 = 1.97429$) | $\|\Delta r\| < 0.002$ |
| **`T05`** | Stationary gravity dispersal & semigroup | **PASS** | `d_zone = (0.0756, 0.1261, 0.1345)`, IBM `ann = (0.550, 0.251, 0.199)`, `sea = (0.549, 0.249, 0.202)` | $\pi = (0.550, 0.250, 0.200)$, $\bar{d}=0.10$, $P_{0.5}^2=P_1$, $P_{1/12}^{12}=P_1$ | `< 0.015` IBM / `1e-11` mat |
| **`T06`** | Matched-productivity archetypes `A/B/C` | **PASS** | $C_C = 0.94273$, IBM $r = (0.10022, 0.09981, 0.10279)$ | $C = 0.94273, R_0 = 1.97429, \lambda = 1.10685, r = 0.10152$ | `< 1e-4` det / `< 0.003` IBM |
| **`T07`** | Juvenile mortality timing & reversal elimination | **PASS** | `prop_E45`: egg `3.09` > rel `2.50` (IBM `3.12 > 2.51`) \| `neo_E45`: rel `3.92` > egg `3.09` (IBM `3.98 > 3.00`) | Proportional `0..3` reverses; age-0 neonate eliminates reversal | Rank flip + `< 3*MCSE` |
| **`T08`** | Conditional competing-risks catastrophes | **PASS** | $p_{\text{ex}} = (0.2078, 0.3775, 0.4498)$, $S_{\text{ad}} = 0.5569$ (exp `0.5566`), $S_{\text{juv}} = 0.4629$ (`0.4629`), YOY/dam `7.01` (`7.04`) | $p_{\text{ex}} = (0.2078, 0.3776, 0.4499)$, hazard scaling exact | `< 4*MCSE` |
| **`T09`** | Capsule timing & maternal independence | **PASS** | `<7 mo` hatch `0 / 0`, `dams(t>=1) = 0`, `h7 = 6419.3` (intact) vs `6409.1` (damless, exp `6403.3`), post-1mo `0.9578` (`0.9584`) | `0` hatch `<7 mo`, identical hatch damless, exact $S_0^{1/12}$ | `< 150` eggs / `0.005` S |
| **`T10`** | Strict cohort accounting reconciliation | **PASS** | `ann = 30` rows, `sea = 180` rows, `100%` reconciled, max residual `0` | `100%` reconciled, zero residual | exact |
| **`T11`** | Bathurst isolation & observation independence | **PASS** | `max_Bathurst = 0`, `latent_identical = TRUE`, survey detections `617` vs `13,631` | `max_Bathurst = 0`, census identical, detections differ | bit-identical |
| **`T12`** | Null-action CRN, serial/parallel parity & plots | **PASS** | `null_diff = TRUE`, `par_ann = TRUE`, `par_sea = TRUE`, lifecycle PNGs rendered (`159 KB` & `183 KB`) | All `TRUE` | bit-identical |

---

## 2. Verification of the Five Independent-Adviser Corrections

1. **Dual-clock parity (`T04`):** Under exact monthly eigenvector initialization (`build_seasonal_initial_state()` in [`R/parameters.R`](../../R/parameters.R)), setting `incubation_months = 0` gives $r = 0.10152 \pm 0.00090\text{ yr}^{-1}$ matching the annual benchmark ($0.10152$), while `incubation_months = 7` preserves $R_0 = 1.97429$ and shifts realized growth to $r = 0.09441 \pm 0.00080\text{ yr}^{-1}$, matching the exact 7-month Euler–Lotka renewal target ($\lambda = 1.09765, r = 0.09317$) within $|\Delta r| < 0.002\text{ yr}^{-1}$.
2. **Stationary gravity dispersal (`T05`):** Gravity detailed balance $P_{1,ij} = \gamma \pi_j$ ($\gamma = 0.10 / 0.595 = 0.1680672$) assigns zone-specific annual departures $(0.0756, 0.1261, 0.1345)$ with weighted mean $\bar{d} = 0.10$, exact semigroup scaling $P_{0.5}^2 = P_1$ and $P_{1/12}^{12} = P_1$, and zero stochastic composition drift (`(0.550, 0.251, 0.199)` annual; `(0.549, 0.249, 0.202)` seasonal).
3. **Matched-productivity archetypes (`T06`):** Exact Archetype `C` ($E = 60, H = 0.45, J = 0.082155$) matches `A` ($24, 0.55, 0.168045$) and `B` ($90, 0.146667, 0.168045$) on $C = 0.94273$, $R_0 = 1.97429$, $\lambda = 1.10685$, and IBM realized growth rates.
4. **Alternative juvenile mortality allocation eliminating Astra's reversal (`T07`):** Verified over 1,500 paired single-pulse replicates (`142` mature females $\to \mathbb{E}[\text{reproducing}] \approx 100$) comparing `+1.8 pp` egg survival ($0.400 \to 0.418$) vs. `40` age-1 releases ($0.70$ post-release multiplier):

| Regime | $S_1 S_2 S_3$ | Analytical Egg ($\Delta$ age-4 F) | Analytical Release ($\Delta$ age-4 F) | IBM Egg $\pm$ MCSE | IBM Release $\pm$ MCSE | Winning Lever |
|---|---:|---:|---:|---:|---:|---|
| **Reference (`E=24`)** | `0.2797` | `+3.085` | `+3.916` | `2.98 ± 0.26` | `3.92 ± 0.05` | Age-1 release |
| **`E=45` proportional `0..3`** | `0.1785` | `+3.085` | `+2.500` | `3.12 ± 0.27` | `2.51 ± 0.04` | **Egg survival (Reversal)** |
| **`E=45` age-0 neonate** | `0.2797` | `+3.085` | `+3.916` | `3.00 ± 0.26` | `3.98 ± 0.05` | **Age-1 release (Eliminated)** |
| **Arch `C` proportional `0..3`** | `0.1678` | `+3.771` | `+2.349` | `3.99 ± 0.30` | `2.35 ± 0.04` | **Egg survival (Reversal)** |
| **Arch `C` age-0 neonate** | `0.2797` | `+3.771` | `+3.916` | `3.49 ± 0.29` | `3.91 ± 0.05` | **Age-1 release (Eliminated)** |

5. **Conditional competing-risks catastrophes (`T08`):** Exact competing-risks inversion against 348-day adult survival $0.695^{348/365} = 0.70692$ yields $p_{\text{adult,excess}} = 0.2078$ (`11/25`), `0.3776` (`14/25`), and `0.4499` (`11/18`), combining with `step_survival()` without `>1` overflow or subtraction bias.

---

## 3. Lifecycle Architecture & Diagrams (`OpenPVA::plot.pva_model()`)

### 3.1 Annual Demographic Benchmark (`dt = 1 yr`, 1 Nov Boundary)
Built natively with `OpenPVA::pva_model()` + `step_*()` in [`R/model_annual.R`](../../R/model_annual.R) (11 interval steps: `harbour_environment`, `acute_hypoxia`, `annual_survival`, `zone_dispersal`, `age_annual`, `clear_release_flag`, `maturation`, `reproduction`, `captive_release`, `gillnet_survey`, `census`):

![Maugean Skate Annual Benchmark Lifecycle](../figures/lifecycle-annual.png)

### 3.2 Seasonal Mechanistic Capsule Prototype (`dt = 1/12 yr`)
Built with `OpenPVA::pva_model()` + native steps + local `pva_process()` modules in [`R/model_seasonal.R`](../../R/model_seasonal.R) (9 interval steps: `seasonal_environment`, `warm_catastrophe`, `monthly_survival`, `monthly_dispersal`, `monthly_age_maturation`, `capsule_incubation_hatch`, `oviposition`, `seasonal_gillnet_survey`, `monthly_census`):

![Maugean Skate Seasonal Capsule Lifecycle](../figures/lifecycle-seasonal.png)

---

## 4. Empirical `OpenPVA v2.4.0` Friction Audit

Five empirically proved, generalisable items—each backed by an executed `< 25`-line R `reprex`—are logged in [`docs/openpva-v2.5-backlog.md`](../openpva-v2.5-backlog.md):
- **`V25-01` (High, `engine`):** No native delayed pre-recruit / immobile egg-capsule stage (`state$globals$capsules` + paired `pva_process()` modules required).
- **`V25-02` (High, `diagnostics`):** `step_age(increment >= 1L)` integer constraint & `dt`-unaware / delay-free `life_table_metrics()`.
- **`V25-03` (Medium, `authoring`):** `compile_scenario()` rejects overrides for parameters referenced only by disabled steps (`enabled = FALSE`).
- **`V25-04` (Low, `authoring`):** `pva_model(dt = ~dt_years)` rejects formula binding for `dt`.
- **`V25-05` (Low, `diagnostics`):** `plot.pva_lifecycle()` hard ~10-char node-label truncation and overlapping crossing edge labels.
