# V1 monitoring assessment

*15 December 2026 · Phase 3C.2 · retrospective evaluation of 2023–25*

The [sealed forecasts](../v1-forecast/README.md) used the 2014, 2021 and 2022 surveys, dated tag histories and environmental and survey predictors. The analysts already knew the public history. Separate code paths and inputs protect the assessment from accidental reuse of withheld responses during fitting. They do not turn this exercise into a prospective trial.

| Comparison | Log predictive mass of the three counts | Increment for small fish given counts | Joint |
|---|---:|---:|---:|
| Constant-rate negative binomial | −15.87 | — | — |
| Random walk in log rate | −16.72 | — | — |
| H0 or HM | −16.04 | −9.24 | −25.28 |
| HA | −16.20 | −9.06 | −25.26 |
| HX | −16.83 | −9.26 | −26.09 |
| Mixture, surveys only | −16.82 | −9.46 | −26.28 |
| Mixture, surveys and tags | −16.61 | −9.17 | −25.78 |

**Higher is better.** The constant rate assigned about 2.09 times the predictive probability of the biological mixture to the observed count block. The mixture assigned 1.12 times that of the walk. HA and H0 differed by only 0.029 natural log units on counts and sizes together. One familiar block cannot rank mechanisms reliably.

All seven hypotheses fail the [reference test](gof/tests.csv) at 0.05. H0 and HM have one common test because the primary observations cannot distinguish them under equal effort. HA and HX pass with the January–July event window or greater dispersion. Only HQ passes in the reference survey-only sensitivity. None of these tests judges the integrated mixture. The [Stage B archive](../ckmr-freeze/README.md) preserves all predictions and the failure flags.

The [technical assessment](../v1-hindcast-report.md) adds the [independent results review](../phase3c-review.md#independent-review-of-the-empirical-results) and [post-lock diagnostics](../v1-diagnostics/README.md). The original tables below are unchanged.

## File guide

| Files | Contents |
|---|---|
| [Assessment](assessment.csv) and [scores](scores.csv) | Count forecasts and composition counts after supplying the withheld length and focal-site denominators. `juvenile` is the <600 mm length category. `wha` is a diagnostic among WHA and Table Head catches. No site marks enter the primary score. |
| [Evidence](evidence.csv), [components](components.csv), [marginals](marginals.csv), [baseline filters](baseline-filters.csv) | Six-survey conditioning. Component prior and posterior mass include calendar and event timing. The `within` column normalises within a hypothesis. |
| [Branch scores](branch-scores.csv) and [structural tests](stress/structural.csv) | Integrated changes of conditioning, then 22 one-at-a-time checks on a common central calendar and January–April window. Compare like outcomes only. In particular, the site-inclusive score adds a response. |
| [Seasonal expectations](seasonal-diagnostic.csv), [modal settings](modal-settings.csv) and [length CDFs](modal-length-cdf.csv) | Dependent diagnostics. Each CDF uses one high-weight grid point per component. It is not an integrated predictive distribution. |
| [Refitted tests](gof/tests.csv) and [profile estimates](gof/profile-settings.csv) | Distinct fixed-law tests with simulation uncertainty. HM reuses H0's profile under equal effort. |
| [Full input digest](input-sha256.csv) and [training digests](../v1-forecast/input-sha256.csv) | SHA-256 fingerprints of the full response object and the sealed model, inputs and engine. |

See the [protocol](../v1-conditional-protocol.md), [synthetic studies](../v1-synthetic-recovery-report.md) and [reproduction guide](../v1-reproduction.md).
