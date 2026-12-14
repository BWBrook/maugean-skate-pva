# CKMR Out-of-Sample Pre-Registration Lock (`CSIRO NESP 4.25`)

*Locked 14 December 2026 (Phase 3B; protocol frozen Phase 3B.1 prior to `V1` hindcast fitting and strictly blind to final CSIRO NESP MaC Project 4.25 point estimates; [Patterson et al., 2026](https://doi.org/10.71676/1289ddb5)).*

---

## 1. Blinded Pre-Registered Targets (`LOCKED_OUT_OF_SAMPLE`)

In [`data/historical-auxiliary-targets.csv`](../../data/historical-auxiliary-targets.csv), all three CKMR target rows remain strictly unpopulated (`observed_value = NA`) prior to Phase 3C model locking:

| Target ID | Exact Estimand Definition in Model | Window | Scoring Weight & Metrics |
|---|---|---|---|
| `ckmr_adult_n_2014_2024` | Arithmetic & geometric mean mature free-swimming abundance $N_{\text{mature}, t}$ across 1 Nov annual boundaries (`2014–2024`), plus mean mature female abundance $N_{\text{mat,F}}$ (paired contrast under `Chao N0 = 3,177` `0+` vs. `>=550 mm` branches) | `2014–2024` (`10` annual intervals) | Log-scale CRPS, log predictive density ($\log p$), `90%` central interval coverage |
| `ckmr_adult_trend_2014_2024` | Finite annual mature population rate $\lambda_{\text{adult}} = (N_{\text{mature}, 2024} / N_{\text{mature}, 2014})^{1/10}$ and OLS log-linear slope $\exp(\hat{\beta}_{\ln N_{\text{mature}}})$ | `2014–2024` | CRPS ($\text{yr}^{-1}$), `90%` interval coverage, directional decline/stability sign probability |
| `ckmr_adult_surv_2014_2024` | Mean realised annual mature survival $\bar{S}_{\text{adult}} = \sum_t \text{survivors}_{\text{mature}, t} / \sum_t \text{mature}_t$ across `2014–2024` (combining baseline senescence, DO response, and acute mortality) | `2014–2024` | CRPS ($\text{yr}^{-1}$), `90%` interval coverage, log predictive density |

---

## 2. Frozen Three-Stage Execution & Unblinding Discipline

1. **Stage A — Fit & CV Without CKMR:** Calibrate competing monitoring hypotheses (`H0, HE, HJ, HA, HM, HQ, HX`) strictly against empirical EPA/BEMP DO forcing (`40/42` seasons empirical), `historical-observations.csv` (using exact binomial denominators `161, 44, 24, 50, 99, 104` and WHA shares), and fold-appropriate auxiliary targets (`n_2014_chao_mth`, `telemetry_2019_deaths_348d`, `2014` raw `68/23/9` catch split in Fold 1; adding `2021–2025` recaptures and `2011–2025` sex ratio only in Full fit).
2. **Stage B — Commit & Freeze Predictions:** Archive each surviving hypothesis's full posterior predictive draws and quantile intervals `(5%, 25%, 50%, 75%, 95%)` for `(ckmr_adult_n_2014_2024, ckmr_adult_trend_2014_2024, ckmr_adult_surv_2014_2024)` across both `0+` and `>=550 mm` `Chao N0` mappings, commit + push the predictions table before checking any external CKMR publication.
3. **Stage C — Single-Pass Out-of-Sample Scoring:** Only after the Stage B commit SHA is recorded may published CSIRO NESP 4.25 estimates (mean and reported uncertainty intervals) be entered to score `H0–HX` by out-of-sample CRPS, log score, and `90%` coverage without post-hoc retuning. Any subsequent joint assimilation (`V1+CKMR`) must be flagged separately from pure out-of-sample discrimination.
