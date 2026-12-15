# Three-survey training record

*15 December 2026 · Phase 3C.2 · forecasts archived before scoring*

The implementation was fixed at [6ffd1ae](https://github.com/BWBrook/maugean-skate-pva/commit/6ffd1ae9d8f02f767a15b202fc7621f6f9b40a07). The forecast run used an isolated copy of the code with exactly three monitoring records (2014, 2021, 2022), the 2018–19 tag data, life schedules, environmental and survey predictors and the three empty CKMR lock rows. It did not have the later monitoring records, seasonal CPUE, appendix counts or length histograms. The publicly reported patterns were already known to the analysts. See the [protocol](../v1-conditional-protocol.md).

## Predicted filtered catches

| Model | 2023 median (95%) | 2024 median (95%) | 2025 median (95%) | Probability of both rebound conditions |
|---|---:|---:|---:|---:|
| Conditional mixture | 36 (6–169) | 30 (4–173) | 41 (7–220) | 0.0913 ± 0.0008 |
| Constant rate | 49 (6–219) | 45 (5–209) | 64 (8–293) | 0.1765 ± 0.0010 |
| Log-rate random walk | 25 (3–146) | 24 (2–175) | 34 (2–304) | 0.0793 ± 0.0006 |

The [rebound calculation](rebound.csv) requires all three years above 2022 and 2024 at least as high as 2014, on the filtered catch per nominal net-hour scale. Monte Carlo SEs are from eight batches. These probabilities describe catches conditional on the known effort and environment.

## How the training evidence changes the mixture

The combined mass of HA and HX is 0.176 under the [survey-only calculation](evidence.csv) and 0.955 after adding the tagged-animal histories. This change depends on sharing the excess hazard between the tagged size class and the population model. The tag-only mass for these two families is 0.980. The surveys add little support for spring catchability within HX, with level weights ranging from 0.145 to 0.248 against 0.20 each a priori. Neither contrast establishes a cause of a population change.

The [prediction table](predictions.csv) gives count distributions and composition probabilities **before** revealing the size and focal-site sample sizes. `juvenile` means a fish below 600 mm, `wha` means WHA conditional on WHA plus Table Head, and `spring_winter` is a ratio of expected survey rates. [Component weights](components.csv), [parameter marginals](marginals.csv), [benchmark filters](baseline-filters.csv) and [seasonal diagnostics](seasonal-diagnostic.csv) retain the conditioning choices. [SHA-256 fingerprints](input-sha256.csv) identify sources and the serialised training object.

Verify the committed packet with `Rscript --vanilla scripts/check_v1_archive.R --forecast`. The forecast stage is complete. Full-period scores are a separate record.

## Demographic quantities before scoring

After the [forecast commit](https://github.com/BWBrook/maugean-skate-pva/commit/533366fd1b300e28e0254fa20f017cbae5a36aa8), [this diagnostic](../../../scripts/run_v1_training_targets.R) transformed the saved component masses into the [training target table](training-targets.csv) in the same isolated directory. It verifies each integrated log evidence against the original values. Run `Rscript --vanilla scripts/run_v1_training_targets.R --workers=8` after `--stage=forecast` to reproduce it. No observation was added and no tuning or refit performed.

The two estimates of mean adult abundance are conditional on applying the same Chao scale to either all free swimmers or the nominal gear-vulnerable group. The training mixture with tags gives medians 353 and 1,451 respectively. The prior alone gives 382 and 1,912. The training-only table is a record of how the evidence changes the distributions. The designated external forecast will condition on the entire monitoring period.
