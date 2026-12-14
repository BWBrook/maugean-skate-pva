# CKMR Out-of-Sample Pre-Registration Lock (`CSIRO NESP 4.25`)

*Locked 14 December 2026 (Phase 3B, prior to `V1` hindcast fitting and prior to public release of final CSIRO NESP MaC Project 4.25 point estimates; [Patterson et al., 2026](https://doi.org/10.71676/1289ddb5)).*

---

## 1. Pre-Registration Purpose

In `data/historical-auxiliary-targets.csv`, three Close-Kin Mark-Recapture (CKMR) target rows are held strictly as **`LOCKED_OUT_OF_SAMPLE`** (`observed_value = NA`):

1. `ckmr_adult_n_2014_2024`: Mean/time-series mature adult abundance (and effective breeding $N_e$ ratio) across `2012–2024` genetic samples;
2. `ckmr_adult_trend_2014_2024`: Posterior annual finite rate of change ($\text{yr}^{-1}$) in adult abundance across `2014–2024`;
3. `ckmr_adult_surv_2014_2024`: CKMR-inferred mean annual adult survival ($\text{yr}^{-1}$) across `2014–2024`.

## 2. Protocol Executed in Phase 3C (`V1`)

Before any recalibration to final published CKMR numbers:
1. Fit competing monitoring hypotheses (`H0, HE, HJ, HA, HM, HQ, HX`) strictly to `2014` + `2021–2022` (and reversed `2023–2025`) CPUE/size/tag/telemetry targets using [`data/historical-observations.csv`](../../data/historical-observations.csv) and [`data/historical-auxiliary-targets.csv`](../../data/historical-auxiliary-targets.csv).
2. Commit and timestamp each surviving hypothesis's forward/backward posterior predictive distribution for `(ckmr_adult_n_2014_2024, ckmr_adult_trend_2014_2024, ckmr_adult_surv_2014_2024)` across both `N0 = 3,177` estimand interpretations (`all 0+` vs. `gear-vulnerable >= 550 mm`).
3. Only after locking and archiving those predictions may CSIRO NESP 4.25 final published estimates be entered to score true out-of-sample predictive skill across `H0–HX`.
