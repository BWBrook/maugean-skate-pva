# `V1` Pre-Fit Synthetic Hypothesis-Recovery, Identifiability & Predictive Calibration Report

*Generated: 15 December 2026 (Phase 3C.1) | Executed via [`scripts/run_v1_synthetic_recovery.R`](../../scripts/run_v1_synthetic_recovery.R) (`980` full-period fits + `280` holdout fits; `100.00%` convergence in `838.3 s` across 4 CPU cores).*

> **Phase 3C.1 Blindness Audit:** No real `2014–2025` monitoring catches, length compositions, or zone shares were fitted in this experiment. All `140` synthetic datasets (`20` replicates × `7` competing hypotheses `H0–HX`) were simulated strictly from fixed mechanistic parameterisations driven by public monthly empirical EPA/BEMP/sonde forcing (`load_v1_monthly_forcing()`), the predictor-only survey calendar ([`data/historical-survey-effort.csv`](../../data/historical-survey-effort.csv)), exact Woolley et al. (2026) sampling denominators (`length_sample_n`, `spatial_catch_total`), and the CSIRO NESP 4.25 CKMR lock (`LOCKED_OUT_OF_SAMPLE`, all values `NA`) preserved untouched.

---

## 1. Non-Empirical True Mechanistic Parameterisations Tested

All hypotheses ran on identical vectorized monthly population dynamics (`simulate_v1_monthly_trajectory()`, matching OpenPVA `mlt$life_table$lambda^12 = 1.097646` benign growth to `2.57e-07` in `0.030 s/call`):

| Hypothesis | Active Mechanism | True Simulation Parameters (`V1` Synthetic) |
|---|---|---|
| **`H0`** | Negative control (gillnet schedule only, benign DO, constant $q_0$) | `log_n2005 = log(1800)`, `log_q0 = log(0.00018)` |
| **`HE`** | Oxygen-dependent egg capsule survival (`5–15 m` & `>15 m`) | `H0` + `do_egg_half = 38.0% sat` |
| **`HJ`** | Post-hatch juvenile (`0–3 yr`) oxygen survival bottleneck | `H0` + `do_juv_half = 36.0% sat` |
| **`HA`** | Episodic Jan–Apr `2019` adult mortality event (`Moreno` window) | `H0` + `logit_cat2019 = qlogis(0.39)` (`p_excess = 0.39`) |
| **`HM`** | Oxygen-avoidance horizontal dispersal (`Beta` score across zones) | `H0` + `beta_move = 0.12` |
| **`HQ`** | DO-dependent availability (`beta_q_do`) & Austral spring (`Sep–Nov`) catchability | `H0` + `beta_q_do = 0.70`, `beta_q_spring = 0.45` |
| **`HX`** | Joint egg DO (`HE`) + `2019` event (`HA`) + spring catchability | `H0` + `do_egg_half = 38.0`, `logit_cat2019 = qlogis(0.39)`, `beta_q_spring = 0.45` |

---

## 2. Hypothesis Recovery & Multi-Model Co-Survival (`980` Full-Period Fits)

### 2.1 Lowest-AICc Confusion Matrix (`outputs/v1_synthetic/confusion-matrix.csv`)

Proportion of replicates ($M = 20$ per true hypothesis) in which candidate $H_j$ achieved the lowest AICc:

| True \ Winner | `H0` | `HE` | `HJ` | `HA` | `HM` | `HQ` | `HX` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`H0`** | **`0.850`** | `0.000` | `0.000` | `0.000` | `0.100` | `0.050` | `0.000` |
| **`HE`** | `0.050` | **`0.850`** | `0.000` | `0.000` | `0.000` | `0.000` | `0.100` |
| **`HJ`** | `0.100` | `0.000` | **`0.800`** | `0.050` | `0.050` | `0.000` | `0.000` |
| **`HA`** | `0.000` | `0.000` | `0.000` | **`0.950`** | `0.000` | `0.000` | `0.050` |
| **`HM`** | `0.000` | `0.000` | `0.000` | `0.000` | **`1.000`** | `0.000` | `0.000` |
| **`HQ`** | `0.100` | `0.100` | `0.000` | `0.000` | `0.300` | **`0.500`** | `0.000` |
| **`HX`** | `0.000` | `0.050` | `0.000` | `0.050` | `0.000` | `0.000` | **`0.900`** |

### 2.2 Multi-Model Survival Set ($\Delta\mathrm{AICc} \le 4$) & Mean Akaike Weights (`survival-set-matrix.csv`)

Proportion of replicates where candidate $H_j$ remains within $\Delta\mathrm{AICc} \le 4$ (with mean Akaike weights in parentheses for diagonal & key rivals):

| True \ Surviving | `H0` | `HE` | `HJ` | `HA` | `HM` | `HQ` | `HX` | Mean $w_{\text{true}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`H0`** | **`1.00`** | `0.90` | `0.90` | `0.90` | `1.00` | `0.45` | `0.00` | `0.420` |
| **`HE`** | `0.15` | **`1.00`** | `0.10` | `0.10` | `0.10` | `0.00` | `0.15` | `0.769` |
| **`HJ`** | `0.45` | `0.30` | **`0.95`** | `0.35` | `0.45` | `0.10` | `0.00` | `0.662` |
| **`HA`** | `0.10` | `0.00` | `0.00` | **`1.00`** | `0.00` | `0.00` | `0.10` | `0.863` |
| **`HM`** | `0.00` | `0.00` | `0.05` | `0.00` | **`1.00`** | `0.05` | `0.00` | `0.974` |
| **`HQ`** | `0.55` | `0.25` | `0.15` | `0.25` | **`0.60`** | **`0.90`** | `0.00` | `0.479` |
| **`HX`** | `0.00` | `0.10` | `0.00` | `0.20` | `0.00` | `0.00` | **`1.00`** | `0.820` |

### Key Identifiability Findings
1. **Strong separation among core biological & telemetry mechanisms (`HM`, `HA`, `HX`, `HE`, `HJ`):** Top-AICc recovery is `80%–100%` across `H0, HE, HJ, HA, HM, HX`, with `HE` and `HJ` cleanly separated (`0%` winner confusion, `≤ 10%` `HE` co-survival under `HJ` ignored in opposite juvenile trends). Under null `H0`, nested single-parameter models (`HE, HJ, HA, HM`) appropriately co-survive (`90%–100%` within $\Delta\text{AICc} \le 4$) rather than being falsely eliminated.
2. **Fundamental identifiability limit on `HQ` (spring catchability):** Under true `HQ`, `HQ` wins only `50%` of replicates (`w = 0.479`) and frequently co-survives with or loses to `HM` (`60%` survival, `30%` wins) and `H0` (`55%` survival). **Reason:** In the annual-total Woolley summary (`2022/2023/2025` all share fixed `{Apr, Jul, Oct}` = `1/3` spring; only `2024` has `{Aug, Sep, Oct}` = `2/3` spring), `beta_q_spring` has weak contrast against year-level DO and spatial variation, hitting its estimation bounds (`[-1.50, +2.00]`, `RMSE = 1.04` in `HQ` and `1.35` in `HX`). Evaluating seasonal catchability credibly requires within-year season-disaggregated CPUE rather than annual totals alone, and co-surviving `H0/HM/HQ` explanations must remain together in management comparisons if empirical data resemble this manifold.

---

## 3. Parameter Recovery & Empirical Uncertainty (`parameter-recovery.csv`)

| Hypothesis | Parameter | True Value | Mean Estimate | Median | Bias | RMSE | `90%` Empirical (`q05–q95`) | Conv. |
|---|---|---:|---:|---:|---:|---:|---|---:|
| **`H0`** | `log_n2005` | `7.49554` | `7.49945` | `7.48302` | `+0.00391` | `0.31136` | `[7.18265, 8.05912]` | `1.00` |
| **`H0`** | `log_q0` | `-8.62255` | `-8.64579` | `-8.56646` | `-0.02324` | `0.38445` | `[-9.34892, -8.11805]` | `1.00` |
| **`HE`** | `log_n2005` | `7.49554` | `7.56305` | `7.53102` | `+0.06751` | `0.24655` | `[7.25333, 7.97429]` | `1.00` |
| **`HE`** | `log_q0` | `-8.62255` | `-8.65112` | `-8.64881` | `-0.02857` | `0.27659` | `[-9.06958, -8.28690]` | `1.00` |
| **`HE`** | `do_egg_half` | `38.00000` | `39.07161` | `38.85813` | `+1.07161` | `6.47322` | `[29.53016, 50.36317]` | `1.00` |
| **`HJ`** | `log_n2005` | `7.49554` | `7.56722` | `7.55770` | `+0.07168` | `0.32423` | `[7.10752, 8.01367]` | `1.00` |
| **`HJ`** | `log_q0` | `-8.62255` | `-8.64563` | `-8.61653` | `-0.02307` | `0.41721` | `[-9.29292, -7.97015]` | `1.00` |
| **`HJ`** | `do_juv_half` | `36.00000` | `36.48119` | `37.24864` | `+0.48119` | `3.96836` | `[29.91926, 42.00261]` | `1.00` |
| **`HA`** | `log_n2005` | `7.49554` | `7.48287` | `7.54290` | `-0.01267` | `0.29857` | `[6.93075, 7.85438]` | `1.00` |
| **`HA`** | `log_q0` | `-8.62255` | `-8.66052` | `-8.73669` | `-0.03796` | `0.38189` | `[-9.12524, -7.94243]` | `1.00` |
| **`HA`** | `logit_cat2019` | `-0.44731` | `-0.57786` | `-0.67077` | `-0.13055` | `0.47033` | `[-1.20113, 0.19910]` | `1.00` |
| **`HM`** | `log_n2005` | `7.49554` | `7.31819` | `7.35682` | `-0.17736` | `0.30783` | `[6.86002, 7.62824]` | `1.00` |
| **`HM`** | `log_q0` | `-8.62255` | `-8.54112` | `-8.52144` | `+0.08144` | `0.29343` | `[-8.93439, -8.11828]` | `1.00` |
| **`HM`** | `beta_move` | `0.12000` | `0.11977` | `0.11652` | `-0.00023` | `0.02595` | `[0.08617, 0.16781]` | `1.00` |
| **`HQ`** | `log_n2005` | `7.49554` | `7.54901` | `7.58609` | `+0.05347` | `0.34713` | `[6.94808, 8.09648]` | `1.00` |
| **`HQ`** | `log_q0` | `-8.62255` | `-8.66910` | `-8.58897` | `-0.04654` | `0.60606` | `[-9.89921, -8.01396]` | `1.00` |
| **`HQ`** | `beta_q_do` | `0.70000` | `0.60494` | `0.55758` | `-0.09506` | `0.24529` | `[0.34458, 1.05400]` | `1.00` |
| **`HQ`** | `beta_q_spring` | `0.45000` | `0.23011` | `0.25198` | `-0.21989` | `1.04205` | `[-1.50000, 1.63100]` | `1.00` |
| **`HX`** | `log_n2005` | `7.49554` | `7.54349` | `7.57928` | `+0.04794` | `0.31538` | `[7.10660, 8.03227]` | `1.00` |
| **`HX`** | `log_q0` | `-8.62255` | `-8.65935` | `-8.53028` | `-0.03680` | `0.67168` | `[-9.71017, -7.83049]` | `1.00` |
| **`HX`** | `do_egg_half` | `38.00000` | `39.63477` | `39.71307` | `+1.63477` | `5.98911` | `[30.71051, 48.12455]` | `1.00` |
| **`HX`** | `logit_cat2019` | `-0.44731` | `-0.54308` | `-0.48680` | `-0.09577` | `0.40851` | `[-1.24420, 0.10574]` | `1.00` |
| **`HX`** | `beta_q_spring` | `0.45000` | `0.15731` | `-0.20154` | `-0.29269` | `1.35137` | `[-1.50000, 2.00000]` | `1.00` |

---

## 4. Temporal Holdout Predictive Coverage (`2014–2022 → 2023–2025`, `predictive-calibration.csv`)

Models were fitted strictly to `2014–2022` (`eval_years_idx = 1:3`, `include_telemetry = TRUE`, `include_full_sample_aux = FALSE` — zero temporal leakage) and evaluated against `2023–2025` observations via 95% Negative Binomial (`CPUE`), Binomial (`<600 mm`), and rounded Multinomial (`WHA`) intervals:

| True Hypothesis | `true_cpue_cov95` | `true_juv_cov95` | `true_wha_cov95` | `best_cpue_cov95` | `best_juv_cov95` | `best_wha_cov95` |
|---|---:|---:|---:|---:|---:|---:|
| **`H0`** | `0.867` | `0.967` | `0.967` | `0.867` | `0.967` | `0.983` |
| **`HE`** | `0.867` | `0.950` | `0.967` | `0.850` | `0.967` | `0.967` |
| **`HJ`** | `0.950` | `0.933` | `0.983` | `0.983` | `0.933` | `0.967` |
| **`HA`** | `0.933` | `0.950` | `0.967` | `0.917` | `0.950` | `0.967` |
| **`HM`** | `0.833` | `0.900` | `0.933` | `0.833` | `0.900` | `0.933` |
| **`HQ`** | `0.817` | `0.933` | `0.917` | `0.883` | `0.933` | `0.883` |
| **`HX`** | `0.917` | `0.917` | `1.000` | `0.917` | `0.917` | `1.000` |

*Audit transparency note:* `true_*` metrics are strictly out-of-sample `2014–2022 → 2023–2025` predictive coverages (`81.7%–95.0%` CPUE with plug-in MLE neglecting parameter variance, `90.0%–100%` composition); `best_*` refits the full-period AICc winner strictly on `2014–2022` catches/telemetry to isolate plug-in model-selection sensitivity. Posterior predictive intervals integrating parameter uncertainty will replace plug-in MLE intervals when scoring real `2023–2025` holdouts in Phase 3C.2.

---

## 5. Non-Circular GOF False-Rejection Rates & Telemetry Censoring Sensitivity

### 5.1 Calibration of Type I Error & Misspecification Power (`false-rejection-rates.csv`)

Comparing matched-truth (`ti == cj`) Type I error and selected cross-hypothesis rejection power under (a) independent plug-in bootstrap (`raw`), (b) finite-df-adjusted plug-in bootstrap (`df_adj`, $df_{\mathrm{eff}} = 25$), and (c) empirical refitted-null 95th percentile (`emp_refit_q95`):

| True \ Fitted | Matched Mean Dev. | `boot_raw` Type I | `boot_df_adj` Type I | `emp_null95` Type I | Power vs `H0` (`emp_null95` / `df_adj`) | Power vs `HA` (`emp_null95` / `df_adj`) |
|---|---:|---:|---:|---:|---:|---:|
| **`H0`** | `28.86` | `0.10` | `0.15` | `0.05` | — | `0.15` / `0.10` |
| **`HE`** | `23.70` | `0.00` | `0.05` | `0.05` | `0.35` / `0.70` | `0.75` / `0.60` |
| **`HJ`** | `22.56` | `0.10` | `0.10` | `0.05` | `0.15` / `0.30` | `0.35` / `0.30` |
| **`HA`** | `20.63` | `0.05` | `0.05` | `0.05` | `0.10` / `0.35` | — |
| **`HM`** | `25.42` | `0.10` | `0.15` | `0.05` | `0.85` / `1.00` | `1.00` / `1.00` |
| **`HQ`** | `22.72` | `0.10` | `0.15` | `0.05` | `0.20` / `0.30` | `0.40` / `0.35` |
| **`HX`** | `17.72` | `0.00` | `0.00` | `0.05` | `0.60` / `0.75` | `0.65` / `0.60` |

*Methodological implication:* Plug-in heuristic `boot_raw` (`0.00–0.10`) and `boot_df_adj` (`0.00–0.15`) vary modestly around nominal `0.05` across models with different effective dimensionality, whereas `emp_refit_q95` (illustrated here across the `M = 20` matched replicates) demonstrates that **true refitted parametric bootstrap ($B \ge 200$ refits per surviving candidate hypothesis)** is required in Phase 3C.2 to maintain exact non-circular $\alpha = 0.05$ GOF rejection on real observations.

### 5.2 Moreno et al. (2020) Table 2 Telemetry Censoring & Mortality-Window Audit (`telemetry-censoring-sensitivity.csv`)

Evaluating `data/telemetry-2019-individuals.csv` alone across the three censoring assumptions (Kaplan–Meier benchmark `0.4339 ± 0.1162 SE`, implied 348-day excess `0.3862`):

| Censoring Assumption | Jan–Apr MLE Excess `cat2019` | Implied `348-d` Survival | Event-Time Log-Lik |
|---|---:|---:|---:|
| **`right_censored_km`** *(primary)* | **`0.2255`** | `0.4923` | `-39.354` |
| **`exits_survive`** *(lower mort. bound)* | `0.1588` | `0.5326` | `-42.771` |
| **`exits_die`** *(upper mort. bound)* | `0.3103` | `0.4407` | `-59.752` |

*Diagnostic window note:* Table 2 records **8 mortality events during `Jan–Apr 2019` and 3 mortality events during `May–Jul 2019`**. Restricting `HA`/`HX` excess hazard strictly to `Jan–Apr` yields MLE `cat2019 = 0.2255` (`348-d` survival `0.4923`), leaving the 3 `May–Jul` deaths on baseline survival alone. Extending a `Jan–Jul` warm-plus-autumn stress window sensitivity alongside `Jan–Apr` is therefore flagged for Phase 3C.2 before fitting real monitoring data.
