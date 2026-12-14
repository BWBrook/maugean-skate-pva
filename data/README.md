# Public Derived Data (`data/`)

Small, public, properly attributed tabular inputs live here with full source citations in [`docs/evidence/`](../docs/evidence/README.md).

Never commit raw third-party PDFs, bulk source workbooks (`> ~1 MB`, kept exclusively in gitignored `data-raw/`), local `archive/` files, or regenerable `outputs/`.

## Schema & Provenance Notes

### `data/parameter-evidence.csv`
- **Schema:** `parameter,value,type,unit,plausible_min,plausible_max,evidence_tier,source,notes` (`59` parameters: `43` provisional Phase 1 reference values + `16` Phase 2 structural/observation/oxygenation/genetics parameters).
- Compatible directly with `OpenPVA::pva_model(params = read.csv("data/parameter-evidence.csv"))` and `OpenPVA::describe_parameters()`.
- **Note on `inbreeding_lethal_equivalents`:** Direct inspection of `OpenPVA::inbreeding_multiplier()` confirms `exp(-lethal_equivalents * inbreeding)`, so the parameter is the **haploid slope $\beta = 2B/2$** (`0.0` purged reference; `1.57`, `3.145`, and `6.00` corresponding to diploid lethal equivalents $2B = 3.14, 6.29, 12.0$).

### `data/vital-rates.csv`
- **Schema:** `age_min,age_max,sex,tl_mm_vbgf,p_surv_benign,p_surv_uncapped,p_mature,p_mature_hazard,p_mature_vbgf,eggs_per_female,hatchlings_benign,hatchlings_operational,hatchlings_if_mature,grant2023_p_surv,grant2023_p_surv_uncapped` (`28` rows: ages `0–13` with terminal `13..Inf` cap for `"F"` and `"M"`).
- **Dynamic binding rule:** Static egg/hatchling columns are deterministic reference benchmarks at `E = 24.0`, `H = 0.55`, `b = 0.85`. Simulation builders (`R/parameters.R`) compute survival, maturation hazards, fecundity, longevity (`10 / 13 / 17 yr`), and optional matched-productivity archetypes dynamically from resolved parameters before building models, with **zero silent $J$ compensation** when `E` or `H` is perturbed during scenario runs.

### `data/epa-bemp-site-mapping.csv` *(Phase 3B.1)*
- Explicit mapping of EPA & BEMP monitoring sites (`BEMP_DO`, `EPA_DO`, `BEMP_EPA_TEMP`) using workbook coordinates to `MH_SwanBasin`, `MH_TableHead`, `MH_WHA`, or `MH_Pre2002_Unlocated` (`1993–2001` MLRRDP sites lacking coordinates, included in `Harbour_All` only). Produced deterministically by `scripts/ingest_epa_bemp_data.py`.

### `data/historical-do-monthly.csv` & `data/historical-temp-monthly.csv` *(Phase 3B.1)*
- Zone × month × depth-stratum (`0-5m`, `5-15m`, `>15m`) aggregates of QC-screened public EPA (`1993–2026`, `% sat` + `mg/L`) and BEMP (`169/171` months `Oct 2011–Dec 2025`, missing `Aug–Sep 2021` flagged `gap_missing`; `mg/L` plus Benson–Krause `% sat` calibrated against overlapping EPA WHA profiles with `0.49% sat` RMSE at `>15 m`).

### `data/historical-forcing-2005-2025.csv`
- Semi-annual `2005–2025` forcing (`42` rows: Austral Warm `Nov–Apr`, Cool `May–Oct`). In Phase 3B.1, **`40/42` rows** replace provisional proxies with direct empirical EPA/BEMP depth-stratum DO & temperature medians (preserving `reconstructed_proxy_gap` only on unsampled `2005 cool` & `2010 warm`), and `mhop_injected_tpd` reflects Ross et al. (2026, pp. 21 & 49) trials and continuous `~3.5 t/d` operation from `5 July 2025` (`>= 2.26 t/d` for `2025 cool`).

### `data/historical-observations.csv`
- Standardised IMAS gillnet series (`6` rows: `2014`, `2021–2025`) with exact Table 1 / Figs. 2 & 8 sample denominators (`net_deployments`, `cpue_catches`, `length_sample_n`, `juveniles_lt600mm_n`, `wha_raw_catch_share`), `cpue_se_interpretation = seasonal_variability`, and `age_length_dependence_flag`.

### `data/historical-auxiliary-targets.csv`
- `15` rows separating fold-safe targets (`2014` Chao `Mth`, `2019` telemetry, `2014` observed `68/23/9` raw catch shares) from `cv_fold_scope = full_sample_only_exclude_from_split_cv` (`2021–2025` recaptures, `2011–2025` sex ratio), `PROVISIONAL_POP_ALLOCATION_NOT_TARGET` (`55/25/20`), and **3 `LOCKED_OUT_OF_SAMPLE` CSIRO NESP 4.25 CKMR rows** (`observed_value = NA`). See [`docs/evidence/v1-historical-data.md`](../docs/evidence/v1-historical-data.md).
