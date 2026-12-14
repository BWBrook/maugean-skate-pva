# Phase 3A–3B Verification Report (`V0.1 + O1–O4 + V1-Data`) — Maugean Skate PVA

*Verified: 14 December 2026 | Engine: [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`) | R `4.6.2`*

> **Scope Summary:** This report documents the completed `V0.1` corrective pass, native monthly egg-stage head-to-head benchmark, decoupled exogenous CRN tapes, `O1–O4` harbour oxygen physics, and `V1` public historical data assembly. Management policy rankings and VoI/adaptive controllers remain deferred until `V1` hindcasts and model weighting are fitted cleanly.

---

## 1. Executable Acceptance Suite (`T01–T18`)

Run from the repository root via:

```bash
Rscript scripts/run_v0_verification.R
```

All **18 / 18** checks PASSED:

| ID | Test | Status | Observed | Expected / Target | Tolerance |
|---|---|---|---|---|---|
| **`T01`** | Engine provenance & data validation | **PASS** | `OpenPVA=2.4.0`, `.check_rate_coverage=TRUE`, `params=59`, `rates=28` | Release `v2.4.0` (`4ae7f58`) API + all 12 rate cols valid | exact |
| **`T02`** | Benign, operational & longevity benchmarks | **PASS** | Benign `2.32270/1.13512`, Op `1.97429/1.10685`, age-5 `8.415`, cap `1.0976/1.1094`, $M_{CY}$ `1.0624/1.1381` | Benign `2.32270/1.13512`, Op `1.97429/1.10685`, age-5 `8.415`, cap `1.0976/1.1094`, $M_{CY}$ `1.0624/1.1381` | `1e-4 / 5e-4` |
| **`T03`** | Grant (2023) historical & corrected parity | **PASS** | Hist `1.27444/1.02797`, Collapsed `1.86549/1.09857` | Hist `1.27444/1.02797`, Collapsed `1.86549/1.09857` | `1e-4` |
| **`T04`** | Corrected dual-clock parity (`0-mo` & `7-mo`) | **PASS** | `ann = 0.10199 (±0.00097)`, `sea0 = 0.10190 (±0.00076)`, `diff = 0.00009 (±0.00123)`, `sea7 = 0.09384 (±0.00061)` | `ann/sea0 = 0.10152`, `sea7 = 0.09317` ($\lambda = 1.09765$, $R_0 = 1.97429$) | $\|\Delta r\| < 0.002$ |
| **`T05`** | Stationary gravity dispersal & semigroup | **PASS** | `d_zone = (0.0756, 0.1261, 0.1345)`, IBM `ann = (0.550, 0.252, 0.198)`, `sea = (0.547, 0.249, 0.204)` | $\pi = (0.550, 0.250, 0.200)$, $\bar{d}=0.10$, $P_{0.5}^2=P_1$, $P_{1/12}^{12}=P_1$ | `< 0.015` IBM / `1e-11` mat |
| **`T06`** | Matched-productivity archetypes `A/B/C` | **PASS** | $C_C = 0.94273$, IBM $r = (0.10022, 0.09981, 0.10279)$ | $C = 0.94273, R_0 = 1.97429, \lambda = 1.10685, r = 0.10152$ | `< 1e-4` det / `< 0.003` IBM |
| **`T07`** | Juvenile mortality timing & break-even $\Delta H^*$ | **PASS** | $\Delta H^* = (2.285, 1.458, 2.285, 1.121, 1.869)\text{ pp}$; `E45` flips (`3.12>2.51` vs `3.98>3.00`); `ArchC_neo` IBM `-0.42` (**unresolved**) | Exact $\Delta H^*$ thresholds; `E45` flips; `ArchC_neo` analytical `+0.145`, IBM unresolved | Rank flip + `< 3*MCSE` |
| **`T08`** | Conditional competing-risks catastrophes | **PASS** | $p_{\text{ex}} = (0.2078, 0.3775, 0.4498)$, $S_{\text{ad}} = 0.5569$ (`0.5566`), $S_{\text{juv}} = 0.4629$ (`0.4629`), YOY/dam `7.01` (`7.04`) | $p_{\text{ex}} = (0.2078, 0.3776, 0.4499)$, hazard scaling exact | `< 4*MCSE` |
| **`T09`** | Capsule timing & maternal independence | **PASS** | `<7 mo` hatch `0 / 0`, `dams(t>=1) = 0`, `h7 = 6419.3` (intact) vs `6409.1` (damless, exp `6403.3`), post-1mo `0.9578` (`0.9584`) | `0` hatch `<7 mo`, identical hatch damless, exact $S_0^{1/12}$ | `< 150` eggs / `0.005` S |
| **`T10`** | Strict cohort accounting reconciliation | **PASS** | `ann = 30` rows, `sea = 180` rows, `100%` reconciled, max residual `0` | `100%` reconciled, zero residual | exact |
| **`T11`** | Bathurst isolation & observation independence | **PASS** | `max_Bathurst = 0`, `latent_identical = TRUE`, survey detections `617` vs `13,631` | `max_Bathurst = 0`, census identical, detections differ | bit-identical |
| **`T12`** | Null-action CRN, serial/parallel parity & plots | **PASS** | `null_diff = TRUE`, `par_ann = TRUE`, `par_sea = TRUE`, lifecycle PNGs rendered (`159 KB` & `192 KB`) | All `TRUE` | bit-identical |
| **`T13`** | Parameter propagation & zero silent $J$ compensation | **PASS** | `11/11` perturbation checks PASS (`E, H, b, female_prob, max_age, n0, disp=0` across both clocks); `J(H=0.568)=0.168045` (`λ=1.11236`) | All `11` valid, $J$ unchanged under `match_productivity=FALSE`, `0` moves at `disp=0` | exact |
| **`T14`** | Independent capsule conservation & incubation-wide exposure | **PASS** | Active run `100%` reconciled; `drop200_caught=TRUE` (`residual=-200`); `s_cat(0mo)=0.450`, `s_cat(3mo)=0.450` (exp `0.450`); `depth_hatch=117/200` | Zero residual normally; `-200` caught; `0mo == 3mo == 0.450`; depth exposure active | `< 0.03` / exact |
| **`T15`** | Shared exogenous CRN tapes across diverging actions | **PASS** | `300/300` catastrophe flags bit-identical across `A0`, `A7`, `H65`; $N_{\text{end}} = (6311.2, 6455.1, 8049.6)$ | Exact identical exogenous catastrophe/climate sequence under diverging trajectories | exact |
| **`T16`** | Native egg stage vs. global capsules comparison | **PASS** | `life_table_metrics()` diff `(2.7e-14, 1.1e-14)`; damless `mother_id` `100%` retained; $r_{\text{nat}} = 0.09375 \pm 0.00097$ (`24.66 s` vs `12.07 s`) | `lt` diff `< 1e-11`, `mother_id=TRUE`, native accounting PASS, $r \approx 0.09317$ | `< 1e-11` / `< 0.003` |
| **`T17`** | `O1–O4` physics, mass conservation & double-count guard | **PASS** | `106/106` checks PASS; `sed_lag(1 yr) = 0.7165` ($e^{-1/3} = 0.7165$); `flow_err = 0.0`; `double_count_guard = TRUE` | Conservation $0 \le I_{\text{hab}} \le I_{\text{ret}} \le I_{\text{nom}}$, zero mid/shallow `O2-O4` plume, guard throws | `1e-10` / exact |
| **`T18`** | `V1` historical data & CKMR pre-registration lock | **PASS** | `obs = 6` rows, `aux = 12` rows (`3` CKMR locked `NA`), `forcing = 42` rows (`2005–2025`) | Schema, tiers, milestones (`1 Nov 2023`, `1 Nov 2024`), and CKMR locks valid | exact |

*Statistical precision note on `T04` (`n_runs = 80` per clock):* The realized annual-minus-zero-delay difference is `0.00009 ± 0.00123 MCSE` (`95% CI: [-0.00232, +0.00250] yr⁻¹`), centered tightly at zero; passing the `±0.002` point-estimate gate while noting that establishing formal two-one-sided equivalence strictly inside `±0.002` at 95% confidence would require `~250+` replicates if tighter statistical equivalence testing is desired.

---

## 2. Break-Even Egg Improvement ($\Delta H^*$) & Reversal Diagnostics (`T07`)

Starting `142` mature age-8 females yields **`99.77` expected surviving mature females** after year-0 survival ($S_8 = 0.702635$) and **`84.81` expected active breeders** ($b = 0.85$). Under the single-pulse intervention comparison ($+1.8\text{ pp}$ egg survival across `100` mature females vs. `40` released age-1 juveniles at $0.70$ post-release multiplier), survival across ages `1..3` cancels analytically, yielding the exact break-even egg-survival gain:

$$\Delta H^* = \frac{40 \times 0.70}{100 \times 0.85 \times E \times S_0}$$

| Regime | $S_1 S_2 S_3$ | Break-even $\Delta H^*$ | Analytical Egg ($\Delta$ age-4 F) | Analytical Release ($\Delta$ age-4 F) | IBM Egg $\pm$ MCSE (`n=1500`) | IBM Release $\pm$ MCSE (`n=1500`) | Status (`+1.8 pp` test) |
|---|---:|---:|---:|---:|---:|---:|---|
| **Reference (`E=24`)** | `0.2797` | **`2.285 pp`** | `+3.085` | `+3.916` | `2.98 ± 0.26` | `3.92 ± 0.05` | Age-1 release wins |
| **`E=45`, proportional `0..3`** | `0.1785` | **`1.458 pp`** | `+3.085` | `+2.500` | `3.12 ± 0.27` | `2.51 ± 0.04` | **Egg wins (Reversal)** |
| **`E=45`, age-0 neonate** | `0.2797` | **`2.285 pp`** | `+3.085` | `+3.916` | `3.00 ± 0.26` | `3.98 ± 0.05` | **Release wins (Eliminated)** |
| **Arch `C`, proportional `0..3`** | `0.1678` | **`1.121 pp`** | `+3.771` | `+2.349` | `3.99 ± 0.30` | `2.35 ± 0.04` | **Egg wins (Reversal)** |
| **Arch `C`, age-0 neonate** | `0.2797` | **`1.869 pp`** | `+3.771` | `+3.916` | `3.49 ± 0.29` | `3.91 ± 0.05` | Analytical `+0.145`; **IBM unresolved** (`diff = -0.42 ± 0.29`) |

Because $\Delta H^*$ depends solely on $E$, $S_0$, and mature female count (while juvenile release outcomes scale with $S_1 S_2 S_3$), **wild fecundity, age-0 survival, and eligible mature female abundance** are high-leverage biological measurements alongside the ARIS juvenile:adult ratio.

---

## 3. Native Egg Stage (`R/model_seasonal_native.R`) vs. Global Capsules (`R/model_seasonal.R`) Benchmark (`T16`)

Head-to-head comparison over `30` benign replicates (`N0 = 3,177` free-swimming skates, `10` years = `120` monthly steps, `workers = 2L`, plus a `pedigree = TRUE` run at `N0 = 400` over `3` years):

| Implementation | Elapsed (`s`) | Realized $r$ ($\text{yr}^{-1}$) | `mother_id` Retained | Accounting Mode | Peak Living Agents in Engine | Notes |
|---|---:|---:|---|---|---:|---|
| **Global capsules** (`R/model_seasonal.R`) | `12.07` | `0.09131` | `FALSE` | Native pop + explicit event-ledger conservation (`T14`) | `8,658` | Fast; eggs stored outside `state$population` (no automatic pedigree links) |
| **Native egg stage (`pedigree = FALSE`)** (`R/model_seasonal_native.R`) | `24.66` | `0.09375` ($\pm 0.00097$) | **`TRUE`** | **100% native `summarise_accounting()`** | `13,579` | Zero custom processes; eggs counted in `N` unless filtered by `stage == "free_swimming"` |
| **Native egg stage (`pedigree = TRUE`, `N0=400`, `3 yr`)** | `0.69` | — | **`TRUE`** | **100% native `summarise_accounting()`** | `752` | Full pedigree & `pedigree_F` seamlessly preserved across incubation (must watch `max_dense_kinship` when adding eggs to `N` at full scale) |

Both routes are now verified and available cleanly: the native egg-stage route is immediately suited for Phase 3 genetics/pedigree (`G0–G3`, `M0–M2`) experiments, while the global-capsule route offers `~2×` faster runtime for large `O1–O4` ensemble sweeps once verified against [`verify_capsule_accounting()`](../../R/diagnostics.R).

---

## 4. Lifecycle Architecture & Diagrams (`OpenPVA::plot.pva_model()`)

### 4.1 Annual Demographic Benchmark (`dt = 1 yr`, 1 Nov Boundary)
![Maugean Skate Annual Benchmark Lifecycle](../figures/lifecycle-annual.png)

### 4.2 Seasonal Mechanistic Capsule Prototype (`dt = 1/12 yr`)
![Maugean Skate Seasonal Capsule Lifecycle](../figures/lifecycle-seasonal.png)

---

## 5. Reassessed `OpenPVA v2.5.0` Friction Backlog

Reassessed items (`V25-01` reframed with native monthly comparison, `V25-02` downgraded to diagnostics ergonomics, `V25-03` closed retaining `v2.4.0`'s strict safeguard, `V25-04` low, `V25-05` expanded with `step_assign()` `role` tagging) are documented in [`docs/openpva-v2.5-backlog.md`](../openpva-v2.5-backlog.md).
