# Public Derived Data (`data/`)

Small, public, properly attributed tabular inputs live here with full source citations in [`docs/evidence/`](../docs/evidence/README.md).

Never commit raw third-party PDFs, bulk source workbooks (`> ~1 MB`, kept exclusively in gitignored `data-raw/`), local `archive/` files, or regenerable `outputs/`.

## Schema & Provenance Notes

### `data/parameter-evidence.csv` & `data/vital-rates.csv`
- **`parameter-evidence.csv`** (`59` parameters: `43` Phase 1 reference + `16` Phase 2 structural/observation/oxygenation/genetics parameters), directly compatible with `OpenPVA::pva_model()` and `describe_parameters()`. Note `inbreeding_lethal_equivalents` encodes the **haploid slope $\beta = 2B/2$** matching `OpenPVA::inbreeding_multiplier()`.
- **`vital-rates.csv`** (`28` rows: ages `0–13` `"F"`/`"M"`). Static egg/hatchling columns are deterministic reference benchmarks (`E = 24, H = 0.55, b = 0.85`). Model builders (`R/parameters.R`) compute survival, maturation hazards, fecundity, longevity (`10 / 13 / 17 yr`), and matched-productivity archetypes dynamically from resolved parameters with **zero silent $J$ compensation** during perturbations.

### Environmental & Logger Data (`data/historical-*.csv`, `data/epa-bemp-site-mapping.csv`) *(Phase 3B.1–3C.1)*
- **`data/epa-bemp-site-mapping.csv`:** Coordinate-based mapping (`BEMP_DO`, `EPA_DO`, `BEMP_EPA_TEMP`) to `MH_SwanBasin`, `MH_TableHead`, `MH_WHA`, or `MH_Pre2002_Unlocated` (`Harbour_All` only).
- **`data/historical-forcing-monthly-2011-2025.csv`** *(New in Phase 3C.1, `2,052` rows):* Zone × month × depth-stratum (`0-5m`, `5-15m`, `>15m`) monthly DO (`% sat`), temperature (`°C`), MHOP (`t/d`), and gillnet closures (`Oct 2011–Dec 2025`). Uses the Aug 2024 EPA BEMP `sonde data` worksheet as primary direct `ODOsat` (`154/154` months, `1,386/1,386` cells, recovering `Aug–Sep 2021` & `May 2023`) and zone-calibrated Benson–Krause conversions (`~26.2–26.9 PSU` at `5–15 m`, eliminating the previous `-3.73 pp` TH/SB bias) for `Aug 2024–Dec 2025`. Produced deterministically & idempotently by `scripts/ingest_epa_bemp_data.py`.
- **`data/historical-do-monthly.csv` & `data/historical-temp-monthly.csv`:** Zone/Harbour-level monthly DO (`% sat` + `mg/L`) and temperature summaries (`1993–2026`).
- **`data/historical-logger-monthly.csv` (`395` rows) & `data/logger-vs-profile-diagnostics.csv` (`464` rows)** *(New in Phase 3C.1):* Continuous mooring logger aggregates (`WHA`, `NearFarm`, `KellyChannel`, `KingRiver`, `GordonRiver`, `2014–2025`) and paired comparison metrics vs. BEMP profile casts (documenting e.g. `2019-04-27` `WHA 10 m` `2.06 mg/L` vs. `WH2/WHN` `6.74/6.73 mg/L`).
- **`data/historical-forcing-2005-2025.csv` (`42` rows):** Semi-annual `2005–2025` forcing (`40/42` empirical DO rows; Ross et al. 2026 MHOP timeline including `2025 cool >= 2.26 t/d`).

### Survey Effort, Monitoring & Individual Telemetry (`V1`) *(Phase 3C.1)*
- **`data/historical-survey-effort.csv`** *(New in Phase 3C.1, `6` rows):* Predictor-only Woolley et al. (2026) survey schedule (`cpue_deployments`, `mean_soak_hours`, `seasons_sampled_list`, `sampling_window_predictor`), strictly segregated from `observed_peak_season_eval`.
- **`data/historical-observations.csv` (`6` rows: `2014, 2021–2025`):** Standardised CPUE catches (`158, 45, 24, 57, 101, 105`), Figure 8 raw spatial totals (`163, 45, 25, 57, 102, 105`), length samples (`161, 44, 24, 50, 99, 104`), `<600 mm` juveniles (`30, 1, 6, 10, 11, 8`), and exact zone catch shares (`2024 WHA = 45%`).
- **`data/telemetry-2019-individuals.csv`** *(New in Phase 3C.1, `25` rows):* Individual follow-up days and fates (`MS06–MS30`, `11` dead, `7` exited/censored, `7` survived) transcribed verbatim from Moreno et al. (2020) Table 2 (`FRDC 2016-068`), supporting Kaplan–Meier (`0.4339 ± 0.1162 SE`) and event-time survival likelihoods.
- **`data/historical-auxiliary-targets.csv` (`15` rows):** Separates `ACTIVE_TARGET` (`2014` Chao `Mth`, `2019` KM survival `0.434`), `INCLUDED_IN_SPATIAL_LIKELIHOOD_DO_NOT_DOUBLE_COUNT` (`2014` spatial split), `FULL_SAMPLE_ONLY_SPANS_CV_FOLDS` (`10/10` recaptures, `389/791` sex ratio), `PROVISIONAL_POP_ALLOCATION_NOT_TARGET` (`55/25/20`), and **3 `LOCKED_OUT_OF_SAMPLE` CSIRO NESP 4.25 CKMR rows** (`observed_value = NA`). See [`docs/evidence/v1-historical-data.md`](../docs/evidence/v1-historical-data.md).