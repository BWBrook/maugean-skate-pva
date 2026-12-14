# `V1` Public Historical Forcing, Empirical EPA/BEMP Hydrography & Observation Protocol (`2005–2025`)

*Updated 14 December 2026 (Phase 3B.1) — all historical environmental, catch, and demographic tables derived strictly from verified public EPA Tasmania REMI workbooks, FRDC reports, and peer-reviewed publications.*

---

## 1. Public EPA Tasmania & BEMP Dissolved Oxygen and Temperature Ingestion

Phase 3B.1 replaced proxy DO/temperature guesses wherever public monitoring profiles exist by ingesting three public EPA Tasmania REMI workbooks (`data-raw/epa/`, gitignored; aggregated deterministically by [`scripts/ingest_epa_bemp_data.py`](../../scripts/ingest_epa_bemp_data.py)):

| Public Workbook / Archive | Raw Records | QC Retained (`dedup`) | Span | Primary Quantities |
|---|---:|---:|---|---|
| BEMP Dissolved Oxygen (`12/2025`) | `157,755` | `151,057` | Oct 2011 – Dec 2025 (`169/171` months; missing `Aug–Sep 2021`) | `14` stations, depth-resolved `mg/L` |
| EPA Dissolved Oxygen (`15/04/2026`) | `55,787` | `54,581` | May 1993 – Mar 2026 | `19` stations, depth-resolved `% sat` & `mg/L` |
| BEMP + EPA Macquarie Harbour Water Temp | `208,426` | `199,058` | May 1993 – Oct 2025 | Paired depth-resolved water temperature (`°C`) |
| High-frequency logger archive (`ZIP`) | 7 workbooks | Documented metadata | Extending back to `2014` (`10m/20m/25m/35m`) | WHA, Near-Farm, Kelly Channel, King R., Gordon R. strings |

### Quality Control, Spatial Mapping & `% Saturation` Conversion
- **QC screening:** Dropped non-finite records, unphysical values (`depth < 0` or `> 60 m`, `DO < 0` or `> 20 mg/L` / `> 160% sat`, `temp < 4` or `> 30 °C`), and exact duplicate cast rows (`6,698` BEMP DO, `1,206` EPA DO, `9,368` temperature rows removed).
- **Site-to-zone mapping ([`data/epa-bemp-site-mapping.csv`](../../data/epa-bemp-site-mapping.csv)):** Mapped directly from workbook station coordinates (`lat > -42.240` → `MH_SwanBasin`; `-42.325 <= lat <= -42.240` → `MH_TableHead`; `lat < -42.325` → `MH_WHA`). Early `1993–2001` MLRRDP sites lacking coordinates in the REMI sheets (`MH7, MH19, MH21–26, MH28, FF1–3`) enter `Harbour_All` only (`MH_Pre2002_Unlocated`) without guessing coordinates.
- **Within-profile stratum aggregation ([`data/historical-do-monthly.csv`](../../data/historical-do-monthly.csv), [`data/historical-temp-monthly.csv`](../../data/historical-temp-monthly.csv)):** Casts are collapsed first to **within-profile (`site × date × depth_stratum`) medians** across `0–5 m`, `5–15 m`, and `>15 m` so high-density profiler casts do not outweigh coarser casts, then aggregated by site-month and zone-month.
- **BEMP `mg/L` → `% sat` calibration:** Where EPA `% sat` is unavailable outside WHA, BEMP `mg/L` is paired with BEMP cast temperature via Benson–Krause (1984) solubility with effective stratum salinity calibrated against overlapping `WH1/WH2/WHN/GR2` EPA profiles (`7.5 PSU` at `0–5 m`, RMSE `3.52% sat`; `16.25 PSU` at `5–15 m`, RMSE `4.22% sat`; `30.25 PSU` at `>15 m`, RMSE **`0.49% sat`**). Both native units (`do_bemp_mgl_median`, `do_epa_pct_median`) and fused `% sat` (`do_pct_fused`) are preserved with explicit `data_tier` tags.
- **Reproduced empirical recovery signal:** Matched EPA station-month paired changes between `2022` and `2024` Cool seasons (`May–Oct`) show median increases of **`+24.90 pp` (un-dedup) / `+25.60 pp` (QC-dedup)** at `5–15 m` (`n = 25`) and **`+32.55 pp`** at `>15 m` (`n = 13`, **`13/13` positive**, min `+15.15 pp`). Consequently, **`40 / 42` seasonal forcing rows** (`2005–2025` in [`data/historical-forcing-2005-2025.csv`](../../data/historical-forcing-2005-2025.csv)) now carry direct empirical DO aggregates, leaving `reconstructed_proxy_gap` strictly on the two unsampled seasons (`2005 cool`, `2010 warm`).

---

## 2. Corrected Historical MHOP Operation & Monitoring Observation Denominators

1. **MHOP Oxygenation Timeline ([Ross et al., 2026](https://www.frdc.com.au/sites/default/files/products/2023-087-DLD.pdf), pp. 21 & 49):**
   - `2024 warm` (`Nov 2023–Apr 2024`): Stage 1 trial (`20–27 Feb 2024`, up to `750 kg/d`) + Stage 2 onset (`17–30 Apr 2024`, `1,300–2,000 kg/d`), `~25 t / 182 d = 0.14 t/d` seasonal mean.
   - `2024 cool` (`May–Oct 2024`): Stage 2 (`1–28 May`, rising to `3,000 kg/d`) + storm-aborted August trial (`2,000–3,000 kg/d`, ~3 wk) + Stage 3 start (`15–31 Oct`, rising to `3,800 kg/d`), `~170 t / 184 d = 0.92 t/d` seasonal mean.
   - `2025 warm` (`Nov 2024–Apr 2025`): Continuous Stage 3 Nov–Dec 2024 (`~3,800 kg/d`, `~242 t` Oct–Jan) + intermittent ops Jan–Apr 2025 (`1.34 t/d` conservative seasonal mean).
   - `2025 cool` (`May–Oct 2025`): Intermittent delivery May–4 July 2025 followed by **continuous stabilisation at `~3.5 t/day` on 5 July 2025** (`119 d × 3.5 / 184 d ≥ 2.26 t/d` seasonal lower bound; previously mis-entered as `0.0`).
2. **Woolley, Moreno & Semmens (June 2026) Observation Denominators ([`data/historical-observations.csv`](../../data/historical-observations.csv)):**
   - Exact sample denominators added across Table 1 and Figs. 2 & 8:
     - `2014`: `328` net deployments, `158` CPUE catches, `161` lengths measured, `30` juveniles `<600 mm`, `9%` WHA share (`~68/23/9` raw catch split).
     - `2021`: `380 / 45 / 44 / 1 / 18%`; `2022`: `420 / 24 / 24 / 6 / 52%`; `2023`: `300 / 57 / 50 / 10 / 39%`; `2024`: `315 / 101 / 99 / 11 / 46%`; `2025`: `424 / 105 / 104 / 8 / 44%`.
   - `cpue_se` values reflect **within-year seasonal variability** across deployments rather than pure binomial/NB sampling variance; length-derived `median_age_f/m` are **statistically dependent** on the length sample.
3. **Fold-Safe Auxiliary Targets ([`data/historical-auxiliary-targets.csv`](../../data/historical-auxiliary-targets.csv)):**
   - `55/25/20` is tagged `PROVISIONAL_POP_ALLOCATION_NOT_TARGET` (initialisation prior only), distinct from the observed `2014` raw catch shares (`68/23/9`, `ACTIVE_TARGET`).
   - `tag_recaptures_same_site_frac` (`2021–2025`, `10/10`) and `sex_ratio_female_share` (`2011–2025`, `389 F : 402 M`) span both CV periods and are tagged `FULL_SAMPLE_ONLY_SPANS_CV_FOLDS` so they are **excluded from split-fold validation** to prevent temporal leakage.

---

## 3. Frozen `V1` Inference, Likelihood & Hypothesis Rejection Protocol *(Locked Before Phase 3C Fitting)*

1. **Estimands & Observation Operator:**
   - Evaluate every observation under an explicit survey selectivity curve $g(L) = \text{plogis}(s \,(L - L_{50}))$ (`114 mm` gillnet) alongside seasonal availability windows (`standardised`, `winter_peak`, `Aug–Oct_restricted`, `spring_peak`).
   - Contrast both `Chao Mth N0 = 3,177` estimand mappings (`all 0+ free-swimming` vs. `gear-vulnerable >= 550 mm`) explicitly.
2. **Joint Likelihood / Discrepancy Scoring Function $\mathcal{L}(\theta \mid H_k)$:**
   - **Standardised CPUE relative index ($\text{2014, 2021–2025}$):** Log-ratio discrepancy weighted by deployment effort and seasonal-variability variance $(\log \widehat{\text{CPUE}}_y - \log \text{CPUE}_y^{\text{obs}})^2 / (2\,\sigma_{\log, y}^2)$, anchored to `2014` (`158` catches / `328` nets) and applying explicit Aug–Oct window censoring in `2024`.
   - **Juvenile `<600 mm` catch composition:** Exact Binomial log-likelihood $k_y^{\text{juv}} \sim \text{Binomial}(n_y^{\text{len}}, p_y^{\text{pred}}(<600\text{ mm}))$ using empirical `length_sample_n` and `juveniles_lt600mm_n` (`30/161, 1/44, 6/24, 10/50, 11/99, 8/104`). Length-derived median ages (`2014, 2021, 2025`) are held strictly as **non-independent posterior-predictive checks**, NOT added to $\mathcal{L}$ to avoid double-counting length samples.
   - **WHA raw catch share (`2014–2025`):** Binomial log-likelihood $\text{round}(s_y^{\text{WHA}} \cdot C_y) \sim \text{Binomial}(C_y, p_y^{\text{WHA, catch}})$ across `C_y = cpue_catches` (`158, 45, 24, 57, 101, 105`), plus `2014` zone catch split (`68/23/9` multinomial check) in Fold 1 / full fit.
   - **2019 acoustic telemetry (`11/25`, sensitivity `14/25` and `11/18`):** Binomial excess mortality likelihood against simulated `2019 warm` warm-season event losses.
   - **Temporal CV & Full-Sample Targets:** Fit `Fold 1` (`2014–2022` CPUE/size/WHA + `2014` Chao $N_0$ + `2019` telemetry) to predict `2023–2025` out-of-sample (zero leakage from `2021–2025` recaptures or `2011–2025` sex ratio); then fit `Full` (`2014–2025` + `tag_recaptures_same_site_frac` + `sex_ratio_female_share`) to lock pre-registered CKMR predictions.
3. **Prior-Predictive Screen & Formal Rejection Rules:**
   - **Prior-predictive filter:** Any parameterisation under `H_k` unable to generate a `2014 → 2022` CPUE decline within the plausible prior manifold (`<= -40%` at `95th` percentile or missing the observed `-77%` direction without violating `Chao 95% CI [1827, 6247]`) fails the prior-predictive screen before posterior calibration.
   - **Rejection criterion:** Reject hypothesis `H_k` if its calibrated multivariate posterior predictive distribution fails `2014–2022` and `2023–2025` joint summary statistics (`juvenile pulse 2022`, `2024–2025 WHA share shift`, `Chao N0`, and `2019` telemetry) at multivariate posterior predictive $p < 0.05$, or predicts viable natural Bathurst Harbour persistence (`N_Bathurst > 0`).
4. **Strict Out-of-Sample CKMR Scoring Protocol:** Detailed in [`ckmr-preregistration-lock.md`](ckmr-preregistration-lock.md); CKMR outcomes remain strictly unseen until Phase 3C posterior predictions are committed and frozen.
