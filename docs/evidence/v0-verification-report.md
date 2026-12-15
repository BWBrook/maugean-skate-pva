# Phase 3A–3C.1 Verification Report (`V0.1 + O1–O4 Coupled + Amended EPA/Sonde V1`) — Maugean Skate PVA

*Verified: 15 December 2026 | Engine: [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`) | R `4.6.2`*

> **Scope Summary:** This report documents all **`26 / 26`** executable acceptance tests (`T01–T26`) covering `V0` benchmarks (`T01–T12`), `V0.1` corrections & native egg comparisons (`T13–T16`), coupled `O1–O4` harbour physics with causal `A6`, spatial `plume_zone_weights`, and non-tautological `wallis_lower` stress closure (`T17, T19`), empirical Aug 2024 EPA BEMP `sonde data`, logger diagnostics & Moreno et al. (2020) Table 2 Kaplan–Meier (`T18, T21, T23`), all five Phase 3C.1 implementation defect regressions (`T20, T24`), monthly vs. seasonal WHA hatch exposure parity (`T25`), and the `980`-fit synthetic hypothesis-recovery audit (`T26`). Real-data `H0–HX` hindcast fitting and `V2–V3` rankings await Barry's Phase 3C.2 review.

---

## 1. Executable Acceptance Suite (`T01–T26`)

Run from the repository root via:

```bash
Rscript scripts/run_v0_verification.R
```

All **`26 / 26`** checks PASSED (`outputs/v0/v0-test-results.csv`):

| ID | Test | Status | Observed | Expected / Target | Tolerance |
|---|---|---|---|---|---|
| **`T01`** | Engine provenance & data validation | **PASS** | `OpenPVA=2.4.0`, `crc=TRUE`, `params=59`, `rates=28` | Release `v2.4.0` (`4ae7f58`) API + all 12 rate cols valid | exact |
| **`T02`** | Benign, operational & longevity benchmarks | **PASS** | Benign `2.32270/1.13512`, Op `1.97429/1.10685`, age-5 `8.415`, cap `1.0976/1.1094`, $M_{CY}$ `1.0624/1.1381` | Benign `2.32270/1.13512`, Op `1.97429/1.10685`, age-5 `8.415`, cap `1.0976/1.1094`, $M_{CY}$ `1.0624/1.1381` | `1e-4 / 5e-4` |
| **`T03`** | Grant (2023) historical & corrected parity | **PASS** | Hist `1.27444/1.02797`, Collapsed `1.86549/1.09857` | Hist `1.27444/1.02797`, Collapsed `1.86549/1.09857` | `1e-4` |
| **`T04`** | Corrected dual-clock parity (`0-mo` & `7-mo`) | **PASS** | `ann = 0.10199 (±0.00097)`, `sea0 = 0.10190 (±0.00076)`, `diff = 0.00009 (±0.00123)`, `sea7 = 0.09384 (±0.00061)` | `ann/sea0 = 0.10152`, `sea7 = 0.09317` ($\lambda = 1.09765$, $R_0 = 1.97429$) | $\|\Delta r\| < 0.002$ |
| **`T05`** | Stationary gravity dispersal & semigroup | **PASS** | `d_zone = (0.0756, 0.1261, 0.1345)`, IBM `ann = (0.550, 0.252, 0.198)`, `sea = (0.550, 0.249, 0.201)` | $\pi = (0.550, 0.250, 0.200)$, $\bar{d}=0.10$, $P_{0.5}^2=P_1$, $P_{1/12}^{12}=P_1$ | `< 0.015` IBM / `1e-11` mat |
| **`T06`** | Matched-productivity archetypes `A/B/C` | **PASS** | $C_C = 0.94273$, IBM $r = (0.10022, 0.09981, 0.10279)$ | $C = 0.94273, R_0 = 1.97429, \lambda = 1.10685, r = 0.10152$ | `< 1e-4` det / `< 0.003` IBM |
| **`T07`** | Juvenile mortality timing & break-even $\Delta H^*$ | **PASS** | $\Delta H^* = (2.285, 1.458, 2.285, 1.121, 1.869)\text{ pp}$; `E45` flips (`3.12>2.51` vs `3.98>3.00`); `ArchC_neo` IBM `-0.42` (**unresolved**) | Exact $\Delta H^*$ thresholds; `E45` flips; `ArchC_neo` analytical `+0.145`, IBM unresolved | Rank flip + `< 3*MCSE` |
| **`T08`** | Conditional competing-risks catastrophes | **PASS** | $p_{\text{ex}} = (0.2078, 0.3775, 0.4498)$, $S_{\text{ad}} = 0.5569$ (`0.5566`), $S_{\text{juv}} = 0.4629$ (`0.4629`), YOY/dam `7.01` (`7.04`) | $p_{\text{ex}} = (0.2078, 0.3776, 0.4499)$, hazard scaling exact | `< 4*MCSE` |
| **`T09`** | Capsule timing & maternal independence | **PASS** | `<7 mo` hatch `0 / 0`, `dams(t>=1) = 0`, `h7 = 6419.3` (intact) vs `6409.1` (damless, exp `6403.3`), post-1mo `0.9578` (`0.9584`) | `0` hatch `<7 mo`, identical hatch damless, exact $S_0^{1/12}$ | `< 150` eggs / `0.005` S |
| **`T10`** | Strict cohort accounting reconciliation | **PASS** | `ann = 30` rows, `sea = 180` rows, `100%` reconciled, max residual `0` | `100%` reconciled, zero residual | exact |
| **`T11`** | Bathurst isolation & observation independence | **PASS** | `max_Bathurst = 0`, `latent_identical = TRUE`, survey detections `617` vs `13,631` | `max_Bathurst = 0`, census identical, detections differ | bit-identical |
| **`T12`** | Null-action CRN, serial/parallel parity & plots | **PASS** | `null_diff = TRUE`, `par_ann = TRUE`, `par_sea = TRUE`, lifecycle PNGs rendered | All `TRUE` | bit-identical |
| **`T13`** | Parameter binding & zero silent $J$ compensation | **PASS** | `11/11` checks PASS (`E, H, b, female_prob, max_age, n0, disp=0`); `J(H=0.568)=0.168045` ($\lambda=1.11236$) | All `11` valid, $J$ unchanged under `match_productivity=FALSE`, `0` moves at `disp=0` | exact |
| **`T14`** | Independent capsule conservation & incubation-wide exposure | **PASS** | Active run `100%` reconciled; `drop200_caught=TRUE` (`res=-200`); `s_cat(0mo)=0.450`, `s_cat(3mo)=0.450`; `depth_hatch=117/200` | Zero residual normally; `-200` caught; `0mo == 3mo == 0.450`; depth exposure active | `< 0.03` / exact |
| **`T15`** | Shared exogenous CRN tapes & matched init across actions | **PASS** | `init_same = TRUE`, `300/300` catastrophe flags bit-identical; $N_{\text{end}} = (5879.0, 6112.9, 7965.8)$ | Identical initial states & `300/300` catastrophe sequence across `A0`, `A7`, `H65` | exact |
| **`T16`** | Native egg stage vs. global capsules comparison | **PASS** | `life_table_metrics()` diff `(2.7e-14, 1.1e-14)`; damless `mother_id` `100%`; $r_{\text{nat}} = 0.09375 \pm 0.00097$ (`28.56 s` vs `16.02 s`) | `lt` diff `< 1e-11`, `mother_id=TRUE`, native accounting PASS, $r \approx 0.09317$ | `< 1e-11` / `< 0.003` |
| **`T17`** | `O1–O4` physics, non-tautological `wallis_lower`, causal `A6` & plume siting | **PASS** | `110/110` PASS; `wallis_err = 2.8e-13 t`; `vol_err = 0.0e+00 m3`, `withheld = 4.41e+08 m3`; `sed_lag = 0.7165`; `plume_TH-WHA = (+1.12, -3.07)` | `100%` pass, `O4` closure `< 1e-9 t`, causal hydro `< 1e-6 m3`, spatial plume `> 0.5 pp` | `1e-6` / exact |
| **`T18`** | `V1` historical data & CKMR pre-registration lock | **PASS** | `obs = 6`, `aux = 15` (`3` CKMR locked `NA`), `forcing = 42` rows (`2005–2025`) | Schema, tiers, policy milestones, and strict CKMR lock | exact |
| **`T19`** | End-to-end DO–demography coupling, time scaling & paired MCSEs | **PASS** | `scale = TRUE`; `A0 = 3221.3`, `A2−A0 = +149.2 (±49.5)`, `A4−A0 = +271.2 (±83.5)`, `A6−A0 = +227.0 (±110.3)`, `A6−A4 = -44.2 (±136.4)`; `Nat = 544.5→591.0`; `Ann = 947.3→1071.3` | $m_{\text{step}}^7 = m_{\text{target}}$; `A2`, `A4`, causal `A6 > A0` with paired MCSE | `1e-12` / strict `>` |
| **`T20`** | Phase 3B.1 `6` defect regressions (`VBGF`, egg depth, `max_age`, release age `2`, `pre-t=0`, CRN) | **PASS** | `8/8` checks PASS (`r_vbgf = 0.05716`, `egg_depth_max_skew = 0.0128`, `crn = (TRUE, TRUE)`) | `8/8` defect regression checks pass | exact / `< 0.02` |
| **`T21`** | Empirical EPA/BEMP/sonde data, Fig. 8 denominators & `V1` fold guard | **PASS** | `169` BEMP mo, `sonde Aug-Sep 2021 = TRUE`, `40/42` emp forcing, `2025c MHOP = 2.26 t/d`, `22→24 deep = +24.8 pp`, Fig. 8 exact (`163..105`, `2024 WHA = 45%`), `cv_leaks = 0` | Complete sonde/BEMP ingestion, Fig. 8 denominators, KM target `0.434`, zero fold leakage | exact |
| **`T22`** | `V25-01` reprex execution & `O3–O4` structural `A2` bound | **PASS** | `v25_acc = TRUE`, `hatched = TRUE`, `f_A2_def = 0.15474`, `f_A2_max = 0.44800` | Fixed `V25-01` reprex compiles/hatches natively; `f_A2` matches exact analytical formula | `1e-12` / exact |
| **`T23`** | Aug 2024 sonde `154/154`, logger diagnostics & Moreno Table 2 KM | **PASS** | `sonde = 154/154` (`1,386` cells), `Apr 2019 WHA logger−cast = -4.67 mg/L`, `KM = 0.4339 ± 0.1162` (`exc = 0.3862`) | `154` mo / `1,386` cells, logger divergence `> 3 mg/L`, KM `0.4339 ± 0.1162` | exact / `1e-3` |
| **`T24`** | Phase 3C.1 defect regressions: native `H`, 2D zone-depth & monthly TL | **PASS** | `native_H_ends = (512.0, 646.0, 879.5)`, `max_zone_depth_err = 0.0027`, `sel_diff = 0.0e+00` | Strict `H` monotonicity, `0.20 ± 0.02` deep share in all 3 zones, zero selectivity mismatch | `< 0.02` / `1e-12` |
| **`T25`** | Monthly vs. seasonal WHA hatch exposure & `V1` growth parity | **PASS** | `hatch_mo = 0.4082` vs `seas = 0.5360` (`diff = +0.1278`); `V1_lam = 1.097646` vs `mlt = 1.097646` (`diff = 2.6e-07`) | Monthly `~0.408` vs seasonal `~0.536`; `V1` growth match `< 1e-4` | `< 0.02` / `1e-4` |
| **`T26`** | Synthetic hypothesis-recovery pipeline & CKMR lock completeness | **PASS** | `6` CSVs ok; `mean_diag = 0.836`, `HM_win = 1.00`, `HQ_win = 0.50`, `mean_cov95 = 0.927`, `conv = 100%`, `CKMR_NA = TRUE` | Complete `980`-fit synthetic recovery audit + strict `NA` CKMR lock | exact |

*Statistical precision note on `T04` (`n_runs = 80` per clock):* Realized annual-minus-zero-delay difference is `0.00009 ± 0.00123 MCSE` (`95% CI: [-0.00232, +0.00250] yr⁻¹`), passing the `±0.002` point-estimate gate.

---

## 2. Phase 3C.1 Coupled `O4` Contrasts with Causal `A6` & Paired MCSEs (`T17`, `T19`, `T22`)

Under shared exogenous tape `seed = 42` (`6` replicates × `3` years, identical starting `N0 = 3,177` free-swimming skates and `init_capsules`), all three interventions produce positive mean gains relative to `A0`, while **causal** `A6` (using an explicit conservative storage buffer without future discharge foresight; redistributed volume `4.41 × 10⁸ m³`, closure error `0.0 m³`) remains statistically indistinguishable from `A4`:

| Contrast / Action | 3-yr Mean `N_alive` | $\Delta N$ vs. `A0` (or Contrast) | Paired MCSE | Dominant Mechanism in Coupled `O4` |
|---|---:|---:|---:|---|
| **`A0` (Status quo)** | `3,221.33` | `0.00` | `0.00` | Degraded deep DO caps benthic egg recruitment |
| **`A2` (`10.3 t/d` deep injection)** | `3,370.50` | **`+149.17`** | `49.52` | Immediate zone-weighted `>15 m` plume uplift (`plume_zone_weights` validated in `T17`) |
| **`A4` (`50%` farm load cut)** | `3,492.50` | **`+271.17`** | `83.46` | Harbour-wide organic load cut across `5–15 m` & `>15 m` (`lag = 3 yr`) |
| **`A6` (Causal hydro flow-window)** | `3,448.33` | **`+227.00`** | `110.33` | Explicit reservoir-buffered hydro redistribution with zero discharge foresight |
| **`A6 − A4` (Direct paired contrast)** | `—` | **`-44.17`** | **`136.37`** | **Ordering between `A4` and causal `A6` unresolved within Monte Carlo noise** |

Under `O3–O4`, `A2` (`10.3 t/d`) effective fraction $f_{\mathrm{A2}}(\eta, w) = \frac{0.70\,\eta\,w}{1 + 0.25\,\eta}$ remains analytically capped at `15.47%` default (`0.15474`) and `44.80%` upper bound (`0.44800`; `T22`), while non-tautological `O4` flux closure holds to `2.8e-13 t` across `wallis_lower` stress cycles (`T17`).

---

## 3. Break-Even Egg Improvement ($\Delta H^*$) & Reversal Diagnostics (`T07`)

Starting `142` mature age-8 females yields **`99.77` expected surviving mature females** ($S_8 = 0.702635$) and **`84.81` expected active breeders** ($b = 0.85$):

$$\Delta H^* = \frac{40 \times 0.70}{100 \times 0.85 \times E \times S_0}$$

| Regime | $S_1 S_2 S_3$ | Break-even $\Delta H^*$ | Analytical Egg ($\Delta$ age-4 F) | Analytical Release ($\Delta$ age-4 F) | IBM Egg $\pm$ MCSE (`n=1500`) | IBM Release $\pm$ MCSE (`n=1500`) | Status (`+1.8 pp` test) |
|---|---:|---:|---:|---:|---:|---:|---|
| **Reference (`E=24`)** | `0.2797` | **`2.285 pp`** | `+3.085` | `+3.916` | `2.98 ± 0.26` | `3.92 ± 0.05` | Age-1 release wins |
| **`E=45`, proportional `0..3`** | `0.1785` | **`1.458 pp`** | `+3.085` | `+2.500` | `3.12 ± 0.27` | `2.51 ± 0.04` | **Egg wins (Reversal)** |
| **`E=45`, age-0 neonate** | `0.2797` | **`2.285 pp`** | `+3.085` | `+3.916` | `3.00 ± 0.26` | `3.98 ± 0.05` | **Release wins (Eliminated)** |
| **Arch `C`, proportional `0..3`** | `0.1678` | **`1.121 pp`** | `+3.771` | `+2.349` | `3.99 ± 0.30` | `2.35 ± 0.04` | **Egg wins (Reversal)** |
| **Arch `C`, age-0 neonate** | `0.2797` | **`1.869 pp`** | `+3.771` | `+3.916` | `3.49 ± 0.29` | `3.91 ± 0.05` | Analytical `+0.145`; **IBM unresolved** (`diff = -0.42 ± 0.29`) |

---

## 4. Lifecycle Diagrams (`OpenPVA::plot.pva_model()`) & Defect Regressions (`T16`, `T24`)

### 4.1 Annual Demographic Benchmark (`dt = 1 yr`, 1 Nov Boundary)
![Maugean Skate Annual Benchmark Lifecycle](../figures/lifecycle-annual.png)

### 4.2 Seasonal Mechanistic Capsule Prototype (`dt = 1/12 yr`)
![Maugean Skate Seasonal Capsule Lifecycle](../figures/lifecycle-seasonal.png)

- **Native Egg Stage & Phase 3C.1 Regressions (`T16`, `T24`):** Native `H` override propagates strictly (`N_end = (512.0, 646.0, 879.5)` at `H = (0.30, 0.55, 0.70)`), decoupled `(patch, depth)` initialisation holds deep egg shares within `0.0027` of `0.20` across all three zones in both implementations, and monthly piecewise-linear VBGF length vectors unify survey selectivity identically (`max_diff = 0.0e+00`) across global and native models.

## 5. `OpenPVA v2.5.0` Friction Backlog

[`docs/openpva-v2.5-backlog.md`](../openpva-v2.5-backlog.md) retains the verified `V25-01` reprex (`T22` passes natively). `OpenPVA v2.4.0` remains fixed and unedited throughout Phase 3C.1.
