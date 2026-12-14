# Public Derived Data (`data/`)

Small, public, properly attributed tabular inputs live here with full source citations in [`docs/evidence/`](../docs/evidence/README.md).

Never commit raw third-party PDFs, bulk files (`> ~1 MB`), or sensitive live monitoring coordinates here; local reference documents remain in gitignored `archive/` and regenerable outputs in gitignored `outputs/`.

## Schema & Provenance Notes

### `data/parameter-evidence.csv`
- **Schema:** `parameter,value,type,unit,plausible_min,plausible_max,evidence_tier,source,notes` (`59` parameters: `43` provisional Phase 1 reference values + `16` Phase 2 structural/observation/oxygenation/genetics parameters).
- Compatible directly with `OpenPVA::pva_model(params = read.csv("data/parameter-evidence.csv"))` and `OpenPVA::describe_parameters()`.
- **Note on `inbreeding_lethal_equivalents`:** Direct inspection of `OpenPVA::inbreeding_multiplier()` confirms `exp(-lethal_equivalents * inbreeding)`, so the parameter is the **haploid slope $\beta = 2B/2$** (`0.0` purged reference; `1.57`, `3.145`, and `6.00` corresponding to diploid lethal equivalents $2B = 3.14, 6.29, 12.0$).

### `data/vital-rates.csv`
- **Schema:** `age_min,age_max,sex,tl_mm_vbgf,p_surv_benign,p_surv_uncapped,p_mature,p_mature_hazard,p_mature_vbgf,eggs_per_female,hatchlings_benign,hatchlings_operational,hatchlings_if_mature,grant2023_p_surv,grant2023_p_surv_uncapped` (`28` rows: ages `0–13` with terminal `13..Inf` cap for `"F"` and `"M"`).
- **Dynamic binding rule:** Static egg/hatchling columns (`eggs_per_female`, `hatchlings_benign`, `hatchlings_operational`, `hatchlings_if_mature`) are deterministic reference benchmarks at `E = 24.0`, `H = 0.55`, `b = 0.85`. Simulation builders (`R/parameters.R`) compute survival, maturation hazards, fecundity, longevity (`10 / 13 / 17 yr`), and optional matched-productivity archetypes dynamically from resolved parameters before building models, with **zero silent $J$ compensation** when `E` or `H` is perturbed during scenario/sensitivity runs.

### `data/historical-observations.csv`
- **Schema:** `year,cpue_mean,cpue_se,pct_change_vs_2014,juv_share_lt600mm,median_age_f,median_age_m,sampling_window,sampling_bias_flag,data_tier,source,notes` (`6` rows covering `2014` and `2021–2025`).
- Standardised IMAS gillnet series and catch size/age summaries compiled strictly from [Woolley, Moreno & Semmens (June 2026)](../docs/evidence/literature-2023-2026.md) and Moreno et al. (Feb 2025).

### `data/historical-auxiliary-targets.csv`
- **Schema:** `target_id,period,observed_value,lower_bound,upper_bound,unit,status,data_tier,source,notes` (`12` rows).
- Holds non-CPUE historical calibration/rejection constraints (`2014` Chao `Mth` $N$, `2019` telemetry survival/censoring, `10/10` same-site recaptures, `389 F : 402 M` sex ratio, `2014` MH zone shares, Bathurst functional absence) plus **3 `LOCKED_OUT_OF_SAMPLE` CSIRO NESP 4.25 CKMR targets** (`observed_value = NA`).

### `data/historical-forcing-2005-2025.csv`
- **Schema:** `step_index,year,season,period_start,farm_load_index,aquaculture_o2_demand_tpd_proxy,mhop_injected_tpd,gillnet_mort_annual,do_regime_mid_pct,do_regime_deep_pct,known_acute_event,temp_anomaly_c,data_tier,source,notes` (`42` semi-annual rows covering `2005–2025` Austral Warm `Nov–Apr` and Cool `May–Oct`).
- Separates dated policy/trial inputs (`policy_milestone_dated`, `empirical_reported`) from reconstructed regime proxies (`reconstructed_proxy`). See [`docs/evidence/v1-historical-data.md`](../docs/evidence/v1-historical-data.md).
