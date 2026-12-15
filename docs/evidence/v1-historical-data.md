# `V1` Public Historical Forcing, Empirical EPA/BEMP/Sonde Hydrography & Observation Protocol (`2005–2025`)

*Updated 15 December 2026 (Phase 3C.1) — all historical environmental, logger, telemetry, and catch tables derived strictly from verified public EPA Tasmania REMI workbooks, FRDC reports, and peer-reviewed publications.*

---

## 1. Public EPA Tasmania & BEMP Dissolved Oxygen, Sonde & Logger Ingestion

Phase 3C.1 upgraded [`scripts/ingest_epa_bemp_data.py`](../../scripts/ingest_epa_bemp_data.py) to strict idempotency (**byte-for-byte identical SHA-256 checksums** across consecutive runs) and integrated four public EPA Tasmania REMI datasets plus high-frequency logger strings (`data-raw/epa/`, gitignored):

| Public Workbook / Archive | QC Retained Coverage | Span | Primary Quantities & Role |
|---|---|---|---|
| **Aug 2024 BEMP `sonde data` workbook** | `145,349` obs (`14` sites) | Oct 2011 – Jul 2024 (**`154/154` months**, **`1,386/1,386`** zone × mo × depth cells) | **Primary direct `ODOsat (%)` source**; completely recovers `Aug–Sep 2021` & `May 2023` gaps |
| **Dec 2025 BEMP Dissolved Oxygen (`12/2025`)** | `151,057` obs (`14` sites) | Oct 2011 – Dec 2025 (`169/171` months) | Depth-resolved `mg/L` (`Aug 2024–Dec 2025` post-sonde extension converted via calibrated salinity) |
| **EPA Dissolved Oxygen (`15/04/2026`)** | `54,581` obs (`19` sites) | May 1993 – Mar 2026 | Depth-resolved `% sat` & `mg/L` |
| **BEMP + EPA Water Temperature** | `199,058` obs | May 1993 – Oct 2025 | Paired depth-resolved temperature (`°C`) |
| **High-frequency logger archive (`ZIP`)** | `395` site-months; `464` cast comparisons | `2014–2025` (`6` strings: WHA, Near-Farm, Kelly Channel, King R., Gordon R.) | Continuous `10m/20m/25m/35m` benthic/mid-water exposure & profile discrepancy audit |

### Salinity Calibration Fix & Monthly Empirical Series ([`data/historical-forcing-monthly-2011-2025.csv`](../../data/historical-forcing-monthly-2011-2025.csv))
- **Resolution of the `-3.78 pp` mid-depth conversion bias:** Earlier BEMP conversion applied a harbour-wide `16.25 PSU` salinity at `5–15 m` (skewed downward by freshwater river-plume WHA stations), understating Table Head & Swan Basin `5–15 m` saturation by **`-3.73 pp mean / -3.85 pp median`** across `303` zone-months against direct sonde readings. Zone × stratum effective salinities calibrated directly against paired `sonde data` eliminated that bias (`MH_TableHead`: `11.31 / 26.16 / 30.55 PSU`, RMSE `3.60 / 3.13 / 0.70%`; `MH_SwanBasin`: `14.45 / 26.52 / 30.83 PSU`, RMSE `4.92 / 3.01 / 0.59%`; `MH_WHA`: `7.94 / 23.62 / 30.30 PSU`, RMSE `3.54 / 5.68 / 0.63%`).
- **Monthly forcing output (`2,052` rows):** `historical-forcing-monthly-2011-2025.csv` fuses direct Aug 2024 sonde `% sat` (`Oct 2011–Jul 2024`), EPA direct `% sat`, and zone-calibrated Benson–Krause BEMP conversions (`Aug 2024–Dec 2025`), paired with monthly MHOP inputs and gillnet closures.

### High-Frequency Logger vs. Cast Profile Discrepancy ([`data/logger-vs-profile-diagnostics.csv`](../../data/logger-vs-profile-diagnostics.csv))
Simultaneous cast and logger records reveal stark vertical/instrument divergence in mid-depth strata that must be audited prior to acute exposure attribution:

| Logger Series / Comparison | Observed Logger Value | Paired Zone / Same-Day BEMP Cast | Diff (`Logger − Cast`) |
|---|---|---|---|
| **WHA `10 m` (`Apr 2019`, monthly)** | `2.18 mg/L` median | `MH_WHA 5–15 m` `~6.74 mg/L` | `-4.56 mg/L` |
| **WHA `10 m` (`2019-04-27` same-day cast)** | `2.06 mg/L` (`q10–q90: 1.80–2.62, n=72`) | `WH2` & `WHN @ 9–11 m`: `6.74` & `6.73 mg/L` | **`-4.68 mg/L`** |
| **WHA `10 m` (`May 2019`, monthly)** | `1.87 mg/L` median | `MH_WHA 5–15 m` `~5.0–6.7 mg/L` | Sharp local divergence |

---

## 2. Corrected MHOP Timeline, Woolley Fig. 8 Denominators & Moreno Telemetry

1. **MHOP Oxygenation Timeline ([Ross et al., 2026](https://www.frdc.com.au/sites/default/files/products/2023-087-DLD.pdf), pp. 21 & 49):** Stage 1–3 trials in `2024` (`0.14` warm / `0.92 t/d` cool seasonal means), `2025 warm` (`1.34 t/d`), and `2025 cool` (`>= 2.26 t/d` anchored on continuous stabilisation at `~3.5 t/d` from `5 July 2025`).
2. **Woolley, Moreno & Semmens (June 2026) Observation & Effort Tables ([`data/historical-observations.csv`](../../data/historical-observations.csv), [`data/historical-survey-effort.csv`](../../data/historical-survey-effort.csv)):**
   - Strictly separates **predictor effort covariates** (`cpue_deployments`, `mean_soak_hours`, `seasons_sampled_list`, `sampling_window_predictor`) from **evaluation-only outcomes** (`observed_peak_season_eval`: `winter_highest`, `spring_highest`) so seasonal peaks never leak as model predictors.
   - Uses exact Table 1 / Fig. 2 catches (`158, 45, 24, 57, 101, 105`), length samples (`161, 44, 24, 50, 99, 104`), `<600 mm` juveniles (`30, 1, 6, 10, 11, 8`), AND **Figure 8 raw spatial totals (`163, 45, 25, 57, 102, 105`)** with exact WHA/TH/SB shares (`2024 WHA = 45%`, `TH = 51%`, `SB = 4%`).
3. **Moreno et al. (2020) Table 2 Individual Telemetry ([`data/telemetry-2019-individuals.csv`](../../data/telemetry-2019-individuals.csv)):**
   - All `25` tagged skates (`MS06–MS30`; `11` dead: `8` in `Jan–Apr`, `3` in `May–Jul`; `7` right-censored array exits; `7` survivors at `344–348 d`). Note source Table 2 misprints `2019` on `MS21` & `MS23` `16/11` exits (corrected to `2018-11-16` matching `2 d` & `1 d` at liberty).
   - Pure base-R Kaplan–Meier benchmark yields **`0.4339 ± 0.1162 SE`** (`all exits survive = 0.560`, `Grant imputation = 0.440`, `in-array = 0.3889`; implied conditional 348-day excess mortality `0.3862`).

---

## 3. Amended Pre-Fit `V1` Inference, Likelihood & Non-Circular Rejection Protocol

Phase 3C.1 reopened and corrected three structural flaws in the frozen Phase 3B.1 protocol ahead of real-data fitting (`R/historical_v1.R`):

1. **Monthly Environmental Exposure (Replacing Seasonal Medians):** Because `do_survival_modifier()` is non-linear and transient hypoxia dips drive acute egg mortality, cohort survival uses monthly resolved forcing. For a WHA `5–15 m` egg cohort over `Aug 2022–Feb 2023`, monthly exposure gives **`40.8%` cumulative survival vs. `53.6%` under seasonal medians** (`12.8 pp` gap; `T25`).
2. **Joint Likelihood $\mathcal{L}(\theta \mid H_k)$ without Shared-Denominator Covariance or Double-Counting:**
   - **Standardised Catch Counts (`2014, 2021–2025`):** Negative Binomial log-likelihood directly on `cpue_catches` (`mu_y = effort_y × pred_cpue_rate_y`), eliminating spurious covariance induced by dividing every year by the `2014` baseline.
   - **Juvenile `<600 mm` Composition:** Binomial log-likelihood on `length_sample_n` and `juveniles_lt600mm_n` evaluated under unified monthly VBGF length selectivity `g(L)` (`L50 = 560 mm`, `slope = 0.025 mm⁻¹`).
   - **Spatial Composition (`Figure 8`):** Overdispersion-adjusted (`phi = 0.85`, respecting `±0.5 pp` integer rounding) Multinomial log-likelihood across WHA/TH/SB totals (`163, 45, 25, 57, 102, 105`). The `2014` spatial split enters **exactly once** (auxiliary `mh_2014_raw_catch_share_*` rows marked `INCLUDED_IN_SPATIAL_LIKELIHOOD_DO_NOT_DOUBLE_COUNT`).
   - **Individual 2019 Telemetry Likelihood (Zero Prior Double-Use):** Exact piecewise-constant monthly hazard survival log-likelihood across all `25` skates (`right_censored_km` primary; `exits_survive` and `exits_die` sensitivities), entered once in the likelihood with no duplicate prior penalty.
   - **Temporal CV & Fold Locks:** `2014–2022 → 2023–2025` split evaluation uses `include_full_sample_aux = FALSE` (excluding `10/10` same-site recaptures & sex ratio) and explicit `include_telemetry = FALSE` on `2023–2025` holdout evaluation.
3. **Non-Circular Model Selection & Simulation-Calibrated Rejection Rules:**
   - **Outcome-conditioned prior decline screening removed:** `H0` and `HQ` are no longer pre-filtered by empirical `2014 → 2022` CPUE drops; all 7 hypotheses enter likelihood/AICc competition symmetrically.
   - **Simulation-calibrated GOF rejection ($p < 0.05$):** Composite GOF deviance thresholds must be calibrated via parametric bootstrap with **refitting (`B ≥ 200`)** per candidate hypothesis rather than fixed heuristic $\chi^2$ cutoffs, allowing genuinely indistinguishable hypotheses (e.g. `HQ/HM/H0` ambiguity documented in [`v1-synthetic-recovery-report.md`](v1-synthetic-recovery-report.md)) to co-survive cleanly into policy robustness evaluations.
4. **Strict Out-of-Sample CKMR Pre-Registration Lock:** Detailed in [`ckmr-preregistration-lock.md`](ckmr-preregistration-lock.md); all 3 `ckmr_adult_*` rows remain `LOCKED_OUT_OF_SAMPLE` (`NA`) and completely unseen until Phase 3C.2 posterior predictions are frozen and committed.
