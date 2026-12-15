# Stage B • Predictions before external comparison

*15 December 2026 · no external close-kin estimate was used or viewed in this analysis*

**These are forecasts from an imperfect model set.** Every hypothesis fails the [fixed reference check](reference-check.csv). HA and HX avoid rejection in two predeclared sensitivities. The reference test does not apply to the nuisance-averaged mixture. We retained all predictions under the [dated agreement](../ckmr-preregistration-lock.md), including those from poorly fitting reference cases. No equilibrium abundance, causal effect or intervention ranking follows from these results.

## Quantities frozen

The [complete table](predictions.csv) has 288 rows. Each of seven hypotheses and a descriptive mixture has two interpretations of the same anchor, three sets of weights and six targets. Quantiles are 5%, 25%, 50%, 75% and 95%. The predictions below are the median and central 90% interval conditional on the six surveys and the tag histories. The absolute figures are averages over time, not a count of animals in 2025.

| 2014–24 mixture target | Anchor on all free swimmers | Anchor on skates ≥550 mm |
|---|---:|---:|
| Mean mature abundance | 359 (213–606) | 1,604 (905–2,962) |
| Geometric mean mature abundance | 349 (206–591) | 1,562 (869–2,905) |
| Mean mature female abundance | 168 (100–283) | 752 (426–1,375) |
| Annual finite rate, endpoints | 0.971 (0.904–1.067) | Same |
| Annual finite rate, log-linear trend | 0.961 (0.902–1.058) | Same |
| Annual mature survival | 0.638 (0.619–0.656) | Same |

There are eleven censuses at the start of 1 November 2014 through 2024, and ten survival intervals. Survival is the summed surviving number of animals already mature at each interval's start divided by their summed number at risk. It includes losses at the maximum modelled age. New maturations do not enter the numerator. The two trend columns define different estimands and have decline probabilities 0.824 and 0.838. Survival of the tagged size class during a single event is a separate quantity.

The Chao estimate scales the mean number present on modelled 2014 survey occasions. In `all` it refers to every free swimmer. In `gear` it refers to those predicted to be ≥550 mm. The latter cutoff is a proxy. Neither branch is a measured inclusion rule. Both have exactly the same likelihood for the monitoring observations. The [historical evidence](../v1-historical-data.md) and [protocol](../v1-conditional-protocol.md) explain the ambiguity.

## How to use the archive

- [State probabilities](state-probabilities.csv) give 1,080 states per mapping, identified by `component` and `state`. Each abundance value is per unit of the shared scale. Multiply by a lognormal anchor of median 3,177 and log SD `log(6247/1827)/(2*qnorm(.975))`. The three weights are the design prior, the survey-only distribution and the survey-plus-tag posterior. Each sums to one across hypotheses within a mapping. For a single hypothesis, restrict to it and renormalise. The two mappings are paired alternatives. Do not pool their masses.
- [Asymmetric anchor](asymmetric-anchor.csv) gives abundance quantiles using separate log SDs below and above the median to reproduce both reported anchor bounds. It is a sensitivity. None of the continuous-scale calculations smooths the finite support for trends or survival.
- [Draw archive](draw-archive.csv) records the SHA-256 digest, seed and draw count. The [generator](../../../R/v1_targets.R) gives 32,768 draws for each hypothesis or mixture and conditioning set, sharing the state and scale across interpretations. The full draw file is regenerated outside Git. Exact state probabilities and numerically integrated quantiles take precedence over empirical quantiles of those draws.
- [Pre-fit code](https://github.com/BWBrook/maugean-skate-pva/commit/6ffd1ae9d8f02f767a15b202fc7621f6f9b40a07), [sealed survey forecasts](https://github.com/BWBrook/maugean-skate-pva/commit/533366fd1b300e28e0254fa20f017cbae5a36aa8) and [training demographic predictions](https://github.com/BWBrook/maugean-skate-pva/commit/f410852b49f2d0094aec6df0f347e782df8c7b62) precede the [held-block scores](../v1-hindcast/scores.csv). The [compact audit](../../../scripts/check_v1_archive.R) recomputes the forecasts from the state table and verifies the same pre-fit distributions in the two target archives. The [reproduction guide](../v1-reproduction.md) describes the ordered run.

The three [external input rows](../../../data/historical-auxiliary-targets.csv) remain empty and locked. This record completes Stage B only. Stage C requires a documented estimand comparison and the [fixed scoring rules](../ckmr-preregistration-lock.md#4-scoring-rules-fixed-before-external-release-to-this-analysis). An incompatible estimate must be marked incomparable. A favourable score cannot fix an incompatible definition.

## Interpretation after independent review

*15 December 2026 · after deposit, before external comparison · no prediction or score changed*

In the original HA model the probability of decline equals the weight on the lower productivity setting (82.9%). In the mixture, every trajectory at benign replacement declines after added historical hazards. That setting contributes 76.3 percentage points to the total 82.4%. Only 3.92% of the endpoint-rate probability lies above 1 and at most 1.02. Filling the gap between productivity settings in an [exploratory analysis](../v1-diagnostics/README.md) lowered the probability of decline to 68.6% at 17 equally weighted log-spaced levels.

The abundance scale supplies 97.6% and 75.9% of the variance in log mean mature numbers in the two interpretations. The conditional survival interval of 0.619–0.656 excludes some plausible alternative medians. In separate HA and HX [structural checks](../v1-hindcast/stress/structural.csv) the medians span 0.591–0.676 as the longevity and mortality schedules change. The span of medians has no assigned coverage level. The [review](../phase3c-review.md) and the [full assessment](../v1-hindcast-report.md) distinguish assumptions from evidence.
