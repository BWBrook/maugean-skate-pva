# Phase 3A–3B.1 Verification Report (`V0.1 + O1–O4 Coupled + EPA/BEMP V1`) — Maugean Skate PVA

*Verified: 14 December 2026 | Engine: [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`) | R `4.6.2`*

> **Scope Summary:** This report documents Phase 3A–3B verification (`T01–T18`) plus Phase 3B.1 integration (`T19–T22`): ingestion of public EPA Tasmania / BEMP dissolved oxygen (`205,638` QC-retained observations) and temperature (`199,058` QC observations), end-to-end DO–demography coupling with exact exposure time-scaling, an evolving `O4` two-layer $\text{O}_2$ mass balance, remediation of all six residual implementation defects, analytical `O3–O4` equilibrium bounds, and the frozen `V1` inference/CKMR protocol. Hindcast fitting (`H0–HX`) and `V2–V3` policy rankings await Barry's Phase 3C review.

---

## 1. Executable Acceptance Suite (`T01–T22`)

Run from the repository root via:

```bash
Rscript scripts/run_v0_verification.R
```

All **22 / 22** checks PASSED:

| ID | Test | Status | Observed | Expected / Target | Tolerance |
|---|---|---|---|---|---|
| **`T01`** | Engine provenance & data validation | **PASS** | `OpenPVA=2.4.0`, `.check_rate_coverage=TRUE`, `params=59`, `rates=28` | Release `v2.4.0` (`4ae7f58`) API + all 12 rate cols valid | exact |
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
| **`T13`** | Parameter propagation & zero silent $J$ compensation | **PASS** | `11/11` checks PASS (`E, H, b, female_prob, max_age, n0, disp=0`); `J(H=0.568)=0.168045` ($\lambda=1.11236$) | All `11` valid, $J$ unchanged under `match_productivity=FALSE`, `0` moves at `disp=0` | exact |
| **`T14`** | Independent capsule conservation & incubation-wide exposure | **PASS** | Active run `100%` reconciled; `drop200_caught=TRUE` (`res=-200`); `s_cat(0mo)=0.450`, `s_cat(3mo)=0.450`; `depth_hatch=117/200` | Zero residual normally; `-200` caught; `0mo == 3mo == 0.450`; depth exposure active | `< 0.03` / exact |
| **`T15`** | Shared exogenous CRN tapes & matched init across actions | **PASS** | `init_same = TRUE`, `300/300` catastrophe flags bit-identical; $N_{\text{end}} = (5879.0, 6112.9, 7965.8)$ | Identical initial states & `300/300` catastrophe sequence across `A0`, `A7`, `H65` | exact |
| **`T16`** | Native egg stage vs. global capsules comparison | **PASS** | `life_table_metrics()` diff `(2.7e-14, 1.1e-14)`; damless `mother_id` `100%`; $r_{\text{nat}} = 0.09375 \pm 0.00097$ (`28.38 s` vs `14.20 s`) | `lt` diff `< 1e-11`, `mother_id=TRUE`, native accounting PASS, $r \approx 0.09317$ | `< 1e-11` / `< 0.003` |
| **`T17`** | `O1–O4` physics, mass balance, hydro volume & gate checks | **PASS** | `108/108` PASS; `max_closure_err = 0.0e+00 t`; `vol_err = 0.0e+00 m3` with `8.81e+08 m3` moved; `sed_lag = 0.7165`; gate non-redundant | `O4` mass balance `< 1e-9 t`, calendar volume `< 1e-6 m3`, non-zero flow & non-redundant halocline gate | `1e-6` / exact |
| **`T18`** | `V1` historical data & CKMR pre-registration lock | **PASS** | `obs = 6`, `aux = 15` (`3` CKMR locked `NA`), `forcing = 42` rows (`2005–2025`) | Schema, tiers, policy milestones, and strict CKMR lock | exact |
| **`T19`** | End-to-end DO–demography coupling & time scaling | **PASS** | `scale_ok = TRUE`; Sea3yr `A0 = 3123.7`, `A2 = 3304.2 (+180.5)`, `A4 = 3474.2 (+350.5)`, `A6 = 3484.8 (+361.2)`; Nat `535.8→610.8`; Ann `947.3→1071.3` | $m_{\text{step}}^7 = m_{\text{target}}$; `A2`, `A4`, `A6` strictly `> A0` across seasonal, native & annual clocks | `1e-12` / strict `>` |
| **`T20`** | All 6 residual implementation defect regressions | **PASS** | `8/8` checks PASS (`r_vbgf = 0.05716`, `m_cy` age 17 preserved, stratified egg depth `max_skew = 0.0049`, `ann max_age=10` kills `10+`, bundle release age `2` adds `40`, pre-`t=0` drop `-200` caught, CRN prefix preserved under `2→3` runs & `12→24` steps) | `8/8` defect regression checks pass | exact / `< 0.02` |
| **`T21`** | Empirical EPA/BEMP ingestion, MHOP timeline & `V1` fold guard | **PASS** | `169` BEMP mo, `1993–2026` EPA, `Aug–Sep 2021` `gap_missing`, `40/42` emp forcing, `2025 cool MHOP = 2.26 t/d`, `22→24 deep = +24.3 pp`, `cv_leaks = 0`, Table 1 exact | Complete EPA/BEMP ingestion, Ross 2026 MHOP timeline, Woolley denominators & zero fold leakage | exact |
| **`T22`** | `V25-01` reprex execution & `O3–O4` structural `A2` bound | **PASS** | `v25_acc = TRUE`, `hatched = TRUE`, `f_A2_def = 0.15474`, `f_A2_max = 0.44800` | Fixed `V25-01` reprex compiles/hatches natively; `f_A2` matches exact analytical formula | `1e-12` / exact |

*Statistical precision note on `T04` (`n_runs = 80` per clock):* Realized annual-minus-zero-delay difference is `0.00009 ± 0.00123 MCSE` (`95% CI: [-0.00232, +0.00250] yr⁻¹`), passing the `±0.002` point-estimate gate.

---

## 2. Phase 3B.1 Coupled `O4` Contrasts & Structural `O3–O4` Equilibrium Bound (`T19`, `T22`)

With end-to-end DO–demography coupling active (`T19`, 3-year `O4` compartment model under shared exogenous tape `seed = 42`, `6` replicates, identical starting `N0 = 3,177` free-swimming skates and `init_capsules`), all three oxygen-related management actions produce non-identical, directionally positive population gains over `A0`:

| Action | 3-yr Mean `N_alive` | $\Delta N$ vs. `A0` | Dominant Mechanism in Coupled `O4` |
|---|---:|---:|---|
| **`A0` (Status quo)** | `3,123.67` | `0.00` | Degraded deep DO (`~24–28%`) caps deep egg recruitment |
| **`A2` (`10.3 t/d` deep injection)** | `3,304.17` | **`+180.50`** | Immediate `>15 m` plume uplift aiding deep benthic eggs despite `30%` copiotroph drawdown |
| **`A4` (`50%` farm load cut)** | `3,474.17` | **`+350.50`** | Reduces both water-column + benthic sediment demand across `5–15 m` and `>15 m` as legacy decays (`lag = 3 yr`) |
| **`A6` (Hydro flow-window management)** | `3,484.83` | **`+361.17`** | Moves transitional discharge into winter peaks (conserving exact calendar-weighted annual volume to `0.0 m³`), opening extra marine recharge windows |

### Explicit Structural Bound on `A2` vs. `A4` in `O3–O4` (`T22`)
At constant baseline farm load (`10.3 t O2/day`), the habitat-effective fraction of nominal demand remaining under `A2` (`10.3 t/d` injection at retention efficiency $\eta$ and plume overlap $w$, after `k_copio = 0.30` copiotroph drawdown and `dim = 0.25` diminishing returns) is strictly bounded analytically by:

$$f_{\mathrm{A2}}(\eta, w) = \frac{(1 - 0.30)\,\eta\,w}{1 + 0.25\,\eta} = \frac{0.70\,\eta\,w}{1 + 0.25\,\eta}$$

| Parameterisation | Retention $\eta$ | Plume overlap $w$ | Effective `A2` Fraction $f_{\mathrm{A2}}$ | Effective Deep Offset (`t O2/d`) | Equilibrium vs. `A4` (`50%` Load Cut) |
|---|---:|---:|---:|---:|---|
| **Default (`O3–O4`)** | `0.75` | `0.35` | **`15.47%`** (`0.15474`) | `1.59 t/d` (`>15 m` only) | `A4` (`50%` = `5.15 t/d` across all strata) strictly higher at equilibrium |
| **Favourable upper bound** | `1.00` | `0.80` | **`44.80%`** (`0.44800`) | `4.61 t/d` (`>15 m` only) | Still `< 50%` equilibrium across all strata; transient sediment lags can reverse short-term ranking |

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

## 4. Lifecycle Diagrams (`OpenPVA::plot.pva_model()`) & Native Comparison (`T16`)

### 4.1 Annual Demographic Benchmark (`dt = 1 yr`, 1 Nov Boundary)
![Maugean Skate Annual Benchmark Lifecycle](../figures/lifecycle-annual.png)

### 4.2 Seasonal Mechanistic Capsule Prototype (`dt = 1/12 yr`)
![Maugean Skate Seasonal Capsule Lifecycle](../figures/lifecycle-seasonal.png)

- **Native Egg Stage (`R/model_seasonal_native.R`):** Matches `OpenPVA::life_table_metrics()` to `~1e-14`, retains `100%` of `mother_id` post-dam-removal, runs `pedigree = TRUE` cleanly (`0.75 s` at `N0 = 400`), and now preserves `p_mature_vbgf` ($r = 0.05716$) and `m_cy_updated` (`max_age = 17`) cleanly (`T20`), running ~`2×` slower than global capsules (`28.38 s` vs `14.20 s` across `30` runs × `10` yr) due to egg-cohort agent volume.

## 5. Reassessed `OpenPVA v2.5.0` Friction Backlog

[`docs/openpva-v2.5-backlog.md`](../openpva-v2.5-backlog.md) now includes the verified compilation fix `newborn_fields = list(stage = "egg", mature = FALSE)` (`T22` passes natively). Engine handoff remains deferred until after `V1` hindcasts.
