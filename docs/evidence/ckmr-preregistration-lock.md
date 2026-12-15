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

## 3. Dated amendment before fitting the monitoring series

**15 December 2026, Phase 3C.1b.** Sections 1–2 preserve the previous record. The following changes supersede the affected parts of Stage A. The targets, census window, probability levels, paired interpretations and order of exposure in Stages B–C remain fixed. No external CKMR estimate informed these changes. See the [methods review](phase3c-review.md), [data audit](v1-historical-data.md) and [conditional protocol](v1-conditional-protocol.md).

- Use the actual dated tag likelihood, once. The Kaplan–Meier summary is descriptive. Use small-fish numerator and sample size from Figure 2 with beta-binomial dispersion uncertainty. The printed appendix is a sensitivity. Use focal site composition diagnostically and in a sensitivity, since deployment fractions by site are unknown. The full-sample sex ratio and recapture summaries are diagnostic only.
- Use the finite integrated comparison and refit-calibrated reference test. Preserve all hypotheses at Stage B, with rejections clearly labelled. Record a conditional mixture solely to describe dependence on model weights. Never rescale the support in response to external outcomes.
- Freeze **prior**, **survey only** and **survey plus tags** distributions. Store the deterministic state probabilities and conditional target values, five quantiles and paired reproducible draws. A compact table and draw digest go in Git. Regenerable draws stay outside Git. The density-free projection gives expected mature survival for each state, including age-cap losses. Only those already mature at the start of a transition contribute to its surviving numerator.
- Apply one common Chao scale per paired draw. Use median 3,177 and log standard deviation $\log(6247/1827)/(2\Phi^{-1}(0.975))$. Also tabulate a two-sided scale matching the two reported bounds. The 550 mm cutoff is a proxy for a poorly sampled size class. Check 500 and 600 mm separately. The 2014 denominator is the mean over the modelled 2014 survey occasions. Adult outcomes use 1 November boundaries. There are **11 abundance censuses and 10 survival intervals**.

## 4. Scoring rules fixed before external release to this analysis

The [scoring functions](../../R/v1_external.R) accept explicit numbers only. They have no data reader and the hindcast does not source them. The [unit check](../../scripts/check_v1_external.R) uses artificial distributions. No automated search or import is part of Stage B.

1. Record the source version, population, sex, maturity definition, census timing, interval, sampling assumptions and uncertainty scale before comparing any external number. Match arithmetic and geometric adult abundance and female abundance only to corresponding estimates. Do the same for endpoint and log-linear trend. If coverage or the estimand differs materially, mark it incomparable. Do not select a mapping or target by its score.
2. Compute the continuous ranked probability score (CRPS) and 90% central interval coverage for the reported point using the underlying frozen distribution. Use log abundance, annual finite rate and survival probability respectively. Report $P(\lambda<1)$ for each trend definition. Keep related targets separate. They share individuals and are not additive independent evidence.
3. For abundance, compute log predictive density on log abundance. For survival, calculate the density on the probability scale, with a logit transformation and its Jacobian. For a comparable two-sided uncertainty interval, approximate the sampling standard deviation by its transformed width divided by twice the corresponding Gaussian quantile. Convolve it with the frozen forecast for this log-score comparison. Document asymmetry or informative priors in the external estimator. Without a usable interval, abundance still has a continuous log density, while finite-support survival receives no density score. Do not introduce a bandwidth after seeing outcomes.
4. No follow-up model revision counts as part of this single external check. Keep any later assimilation separate. The three cells of the public input table remain empty until the prediction commit has been recorded and Stage C is initiated.

## 5. Stage B recorded before external comparison

**15 December 2026.** The [prediction archive](ckmr-freeze/README.md) is in commit [6f9650c7b275de571ca5b9147d2f8cae9c8bd715](https://github.com/BWBrook/maugean-skate-pva/commit/6f9650c7b275de571ca5b9147d2f8cae9c8bd715). The following GitHub Actions creation times in UTC document when the service saw each push. They corroborate deposit order. They cannot certify what any investigator knew.

| Record | Git commit | GitHub run on 15 December 2026 |
|---|---|---|
| Pre-fit code and protocol | [6ffd1ae](https://github.com/BWBrook/maugean-skate-pva/commit/6ffd1ae9d8f02f767a15b202fc7621f6f9b40a07) | [02:56:13](https://github.com/BWBrook/maugean-skate-pva/actions/runs/49450890943) |
| Three-survey forecasts | [533366f](https://github.com/BWBrook/maugean-skate-pva/commit/533366fd1b300e28e0254fa20f017cbae5a36aa8) | [02:59:34](https://github.com/BWBrook/maugean-skate-pva/actions/runs/49451327824) |
| Training demographic predictions | [f410852](https://github.com/BWBrook/maugean-skate-pva/commit/f410852b49f2d0094aec6df0f347e782df8c7b62) | [03:01:37](https://github.com/BWBrook/maugean-skate-pva/actions/runs/49451627299) |
| Six-survey forecasts for external targets | [6f9650c](https://github.com/BWBrook/maugean-skate-pva/commit/6f9650c7b275de571ca5b9147d2f8cae9c8bd715) | [03:13:44](https://github.com/BWBrook/maugean-skate-pva/actions/runs/49453271300) |

The implementation lead kept final external outcomes out of this work. The independent adviser received no such outcomes and reported using none. The public monitoring patterns were already familiar. No assertion is made here about other investigators' prior exposure. Record any earlier awareness of the external results, even qualitative awareness, before calling a subsequent comparison blind.

**Reporting order after the Stage B review.** Lead with the integrated mixture conditioned on six surveys and the tags. Present both abundance mappings together. The two mappings give the same trend and survival. Report all matched estimands, the survey-only and prior comparators, and the seven hypothesis-specific results, including all reference failures. Do not interpret any single best-scoring row as a selected model. The [exploratory checks](v1-review-experiments.md) and the integrated calibration can change the interpretation of the freeze, never its prediction set.

Keep the scores in §4. Record comparability before scoring, including the difference between a fitted constant adult survival parameter and ten risk-weighted intervals with age-cap losses. An interval covering a point can span a gap in the finite forecast distribution. A noisy point outside an interval is not by itself evidence of predictive failure. Label any supplementary measurement-error diagnostic separately. Stage C has not begun.
