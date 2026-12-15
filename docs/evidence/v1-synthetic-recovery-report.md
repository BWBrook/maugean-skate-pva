# Can six surveys distinguish the proposed mechanisms?

*Phase 3C.1b · 15 December 2026 · synthetic histories using the historical survey designs*

**The survey design has little power to distinguish early survival from selectivity and background productivity.** Tagged-animal histories can separate a strong adult event, provided the excess hazard transfers to the population of interest. Under equal site effort the two aggregate survey responses cannot distinguish movement from neutral demography. These results justify a conditional prediction exercise. They do not justify choosing a cause from the largest model weight.

![False attribution to early survival and cross-model rejection under synthetic histories](../figures/v1-audit.png)

[Reproduce the studies](v1-reproduction.md) · [Analysis protocol](v1-conditional-protocol.md) · [Independent methods review](phase3c-review.md) · [Previous 140-dataset pilot](https://github.com/BWBrook/maugean-skate-pva/blob/b7c649e/docs/evidence/v1-synthetic-recovery-report.md)

## 1. Development experiments

Synthetic outcomes use the real effort schedule and oxygen history. No empirical annual catch, size or site count enters a simulation. Each simulated survey has a negative-binomial filtered count, additional catches on the remaining deployments and a shared raw pool. Sample sizes for length and the two focal sites are drawn from that pool. The basic model assumes conditionally independent margins. A stress case samples measured fish within site without replacement. Tag release dates are held fixed and deaths and exits are generated independently of the observed fates.

The first study used 20 generating cases × 200 replicates with a free selectivity midpoint. A paired comparison fixed the midpoint at 560 mm for four of those cases. In the [second study](v1-audit/joint-design.csv), 28 × 200 datasets challenged all seven families with 199,530 structural rows, comparing 49 log-rate quadrature nodes per row. The shared cases use matching seeds across studies. They must not be counted as independent replications. Each fit used a three-year training block (2014, 2021, 2022) before evaluation on 2023–25 and a separate six-survey fit. The synthetic studies compute integrated likelihoods directly. There is no optimiser convergence statistic.

These two development studies used a binomial size likelihood, a focal site likelihood, a tagged survival proxy based on a marked mature population cohort, one event window and an HX recruitment pulse. The [revised reference](#3-independent-cross-model-rejection-test) uses a different observation law after independent review. The [integrated forecast](#5-integrated-forecast-check) goes further by averaging over nuisance settings.

### Selectivity and productivity

When the true midpoint was 580 mm, holding it at 560 mm assigned the largest weight to HE or HJ in 85.5% of the full datasets. Freeing the midpoint reduced this to 20%. For a steeper true curve, freeing the midpoint alone increased false attribution from 58% to 84%. A flexible midpoint cannot correct every error in the shape of the curve. See the [initial paired test](v1-audit/initial-retention.csv).

| True neutral case | Midpoint only | Add slope | Add productivity | Both | Paired change with both ± MCSE |
|---|---:|---:|---:|---:|---:|
| Midpoint 600 mm and slope 0.045 | 84.0% | 30.0% | 33.0% | 17.5% | −66.5 ± 3.5 pp |
| Independent 594 mm and 0.0425 | 78.5% | 31.5% | 35.5% | 20.0% | −58.5 ± 3.6 pp |
| Replacement productivity, reference curve | 82.0% | 83.0% | 50.0% | 51.5% | −30.5 ± 3.3 pp |

These are frequencies of HE or HJ receiving the most support, calculated from the [paired factorial experiment](v1-audit/ablation.csv). Under replacement the two families led 103 times in 200 trials, yet their **combined** mass exceeded 0.8 just once. Their average combined mass was 0.416. The [support table](v1-audit/early-attribution.csv) separates these statements.

### Recovery, intervals and edge mass

Under the operational reference cases the frequency of recovering the generating family in the full period ranged from 23% for HQ to 89.5% for HA. HE and HJ reached 65% and 69% respectively, declining to 47% and 17.5% for their weaker effects. H0 and HM often exchanged places. These are conditional on the specified generating effect, not tests of which explanation is true in Macquarie Harbour.

- [Full and training confusion](v1-audit/joint-confusion.csv) include exact binomial 95% intervals over 200 datasets per row. Monte Carlo SE is at most 3.54 percentage points.
- [Parameter recovery](v1-audit/joint-parameter-recovery.csv) conditions on being given the true family. In HQ the spring coefficient's mean 95% interval width was 3.23 over a 3.5-wide range. Mean mass on the two endpoints was 37.5%, close to the prior 40%. The HM movement interval averaged 0.299 over a width of 0.30. In HA the cumulative excess parameter had RMSE 0.102 with 94.5% interval coverage. Broad coverage alone says little about learning.
- [Held-out scores and coverage](v1-audit/joint-predictive.csv) use 4,096 draws and average over the three survey years within each replicate before calculating MCSE. Across the seven operational cases, mixture 95% coverage was 93.8–97.5% for counts, 89.8–97.5% for small fish and 95.2–97.2% for WHA. When true dispersion exceeded the fitted value, count coverage fell to 76.5% or site coverage to 72.2% in the respective stress cases.
- [Grid sensitivity](v1-audit/resolution.csv) used twelve independent synthetic series in two folds. Increasing the log-rate quadrature from 49 to 97 nodes changed model probabilities by at most $5.1\times10^{-9}$. Adding selectivity midpoints or slopes changed them by at most 0.009. Shifting mechanism levels moved probabilities by as much as 0.164 and changed the leading family in two comparisons. The latter is substantive prior sensitivity.

The [initial bootstrap](v1-audit/initial-calibration.csv) used 2,600 independent outer datasets and the [joint bootstrap](v1-audit/joint-calibration.csv) 3,000, each with 249 refits of the stipulated family. Across the seven on-grid joint cases, rejection at 0.05 ranged from 2.5% to 7.5%. The July event case gave 25.5%, excess count dispersion 41.0% and excess site dispersion 37.5%. These checks motivated the revised windows and the dispersion comparisons.

## 2. What the tag records contribute

The [paired tag experiment](v1-audit/tag-confusion.csv) drew 200 histories under each of nine cases, changing only the availability of the tag likelihood for each pair. The six distinct response families use the revised fixed reference law, with no site score. Without tags, H0 and HM remain observationally identical. With tags they still coincide.

| Generator | Correct full fit, surveys alone | With tags | Mean gain in held-out joint log score ± paired MCSE |
|---|---:|---:|---:|
| H0 | 55.5% | 66.0% | +0.030 ± 0.023 |
| HA | 41.5% | 86.0% | +0.239 ± 0.039 |
| HE | 53.0% | 56.5% | +0.097 ± 0.014 |
| HJ | 40.5% | 53.5% | −0.170 ± 0.024 |
| HX | 29.0% | 53.5% | +0.111 ± 0.030 |

Under HJ, better recovery of the generating label coexisted with poorer prediction. The [paired scores](v1-audit/tag-scores.csv) evaluate future survey outcomes only. When the tag event extended to July but the fitted window ended in April, HA recovery with tags fell to 74%.

## 3. Independent cross-model rejection test

The [power matrix](v1-audit/power.csv) uses 12 generators × 100 fresh datasets × six distinct fits × 249 bootstrap refits. H0/HM reuse one verified test. The reference has a central visit schedule, linear soak, count size 6, beta-binomial length concentration 80, independent tagged-size baseline 0.695 and a January–April excess event. It excludes the site block and the HX hatch pulse. Every bootstrap sample refits the complete candidate grid and rate. The 84 exhaustive comparisons in the [protocol checks](../../scripts/check_v1_protocol.R) cover all 102,330 structural rows of the seven families for each generated design.

For the seven corresponding hypotheses, rejection of the generating family varied from 1 to 5 per 100 datasets. H0 was rejected in 5% under HE, 9% under HJ, 93% under HA and 68% under the specified strong HQ generator. In 100 trials, an estimate of 5% has an exact 95% interval of roughly 1.6–11.3%. A failure to reject H0 gives little evidence against an egg or juvenile mechanism.

All families failed together in 1–5% of cases for the seven generators and in 52% under increased count and size dispersion. All failed in 100 of 100 positive controls with intentionally alternating extreme size compositions. The reference test is sensitive to its noise assumptions. It can reject the whole set.

## 4. Checks on the range of expectations

These checks use known descriptive summaries of the survey record without fitting them. Under linear soak the 2024 to 2022 ratio of filtered catches per nominal net-hour is 5.99. With central timing the largest expected ratios were 1.19 in H0, 1.17 in HE, 1.18 in HJ and 1.95 in HX. HQ permits much wider variation. The WHA to Table Head catch odds increased 7.76-fold between 2014 and 2025. The maximum expected ratio under HM and equal site effort is 1.00. The ratio of spring to winter mean CPUE was about 18.49 times higher in 2025 than in 2022. HQ permits a change of at most 8.12 with central timing, 13.09 with early and 5.14 with late timing.

These [expectation ranges](v1-audit/diagnostic-ranges.csv) contain no sampling variation and are **not predictive intervals**. The seasonal ratios are particularly sensitive to a small denominator. Survey effort, seasonal concentration and site use deserve separate checks when interpreting any fit.

## 5. Integrated forecast check

The [final calibration script](../../scripts/run_v1_calibration.R) uses a separate seed range. It draws 200 histories from the full protocol's design prior, plus 100 each under replacement, an off-grid steep retention curve, a step in site effort and within-age length scatter. Each training fit integrates the common calendar, event timing, rate, soak and dispersion grids. Its predictive intervals use 4,096 trajectories across the later three surveys. Randomised ranks allow ties on discrete trend and survival support. The [calibration results](v1-audit/integrated-calibration.csv) and [individual replicates](v1-audit/calibration-replicates.csv) retain the original design.

After examining the first three batches, we added two separately seeded controls of 100 fixed H0 and 100 fixed HA histories. The purpose is to distinguish concentration of randomised ranks at a fixed truth near a boundary from a failure of calibration averaged over the prior. Uniform ranks are expected under the generating prior, not for each fixed parameter value. The original 600 cases and primary protocol are unchanged. At the [interim look](v1-audit/calibration-interim.csv), the mean survival rank was 0.517 in 57 draws from the prior but 0.874–0.909 in three fixed settings with steep retention, length scatter or a site-effort step. The [supplementary controls](v1-audit/control-calibration.csv) test the same rank behaviour under fixed settings inside the model.

| Generator | Histories | Catch | Small | WHA | Growth rank in band | Survival rank in band | HE or HJ top |
|---|---:|---:|---:|---:|---:|---:|---:|
| Joint prior | 200 | 95.5% | 98.5% | 96.5% | 86.5% | 84.5% | 37.5% |
| Replacement H0 | 100 | 98.3% | 99.0% | 99.0% | 100% | 100% | 79% |
| Steeper retention | 100 | 97.0% | 99.3% | 100% | 61% | 59% | 39% |
| Step in site effort | 100 | 98.7% | 98.0% | 89.7% | 60% | 57% | 41% |
| Length scatter | 100 | 98.7% | 97.0% | 98.3% | 70% | 70% | 46% |
| Fixed H0 control | 100 | 97.7% | 98.3% | 99.3% | 72% | 67% | 41% |
| Fixed HA control | 100 | 97.7% | 98.7% | 99.3% | 76% | 89% | 1% |

Catch, small fish and WHA give mean coverage of 95% predictive intervals across three later surveys. The unit for Monte Carlo error is the simulated history. Small fish and WHA use conditional sample sizes. Growth and survival use the percentile of the true value in the **training** posterior, randomising within any point mass. The table shows how often that percentile falls between 5% and 95%. It is different from counting which truths fall in an inclusive 90% interval. For the 200 prior draws the mean ranks were 0.501 and 0.493, with central fractions 0.865 ± 0.024 and 0.845 ± 0.026 MCSE. The lower than expected survival fraction warrants replication. Under fixed H0, mean survival rank was 0.889 even with no misspecification. H0 places truth at the upper edge of the candidate space.

The generating response family received the highest weight in 48.5% ± 3.5 points MCSE of prior histories, combining H0 with HM. Under replacement H0, an early-life mechanism led in 79% ± 4.1 points MCSE. Forecasts can cover most observations while the process remains uncertain. The table describes repeated designs under the simulator. It is not a test of the observed population.

## 6. Independent replication of the prior ranks

**The low survival fraction in the first 200 prior histories did not recur.** We [specified the replication](https://github.com/BWBrook/maugean-skate-pva/commit/c0581ba0c475540e1311066ef531f86b6c1cc297) before generating exactly 1,000 new histories. In each history we recovered the endpoint growth rate and risk-weighted survival using the first three and then all six surveys, with the same tag data. Each fit integrated the original 616,410 rows. No data from the first 200 enter these summaries.

| Target | Surveys | Mean randomised rank ± MCSE | Rank in central 90% ± MCSE | Truth inside inclusive 90% interval |
|---|---:|---:|---:|---:|
| Annual growth from endpoints | 3 | 0.522 ± 0.009 | 91.0% ± 0.9 pp | 94.5% |
| Annual growth from endpoints | 6 | 0.512 ± 0.009 | 91.0% ± 0.9 pp | 95.0% |
| Mature survival | 3 | 0.513 ± 0.009 | 90.2% ± 0.9 pp | 94.6% |
| Mature survival | 6 | 0.501 ± 0.009 | 90.0% ± 0.9 pp | 94.1% |

[Individual histories](v1-audit/rank-replication.csv) · [Summaries](v1-audit/rank-summary.csv) · [Paired changes](v1-audit/rank-paired.csv) · [Decile counts](v1-audit/rank-histogram.csv)

Let $L$ be fitted mass strictly below the true demographic value, $M$ mass tied with it to within $10^{-10}$ and $U$ a separate uniform variate. The rank is $L+UM$. Inclusive intervals cover all of a tied mass at either included endpoint, explaining their higher coverage. As a further diagnostic, integrating over $U$ instead of drawing it gives central fractions of 90.1%, 90.4%, 90.2% and 90.0% in table order. The paired full-minus-training change in the randomised central fraction was 0.0 ± 1.0 percentage points for growth and −0.2 ± 1.0 points for survival.

There is a residual imbalance in the **training growth ranks**. The mean is 2.4 Monte Carlo SEs above 0.5, with 77–120 cases per decile. The Pearson discrepancy from equal decile counts is 20.36 on nine degrees of freedom (nominal $p=0.016$), versus 10.98 in the six-survey fit. This is an exploratory diagnostic among correlated checks. The mean growth rate generated was 1.00215 versus a design mean of 1.00172. The numerical replay below found no arithmetic explanation for the rank imbalance. We retained the fixed sample size and the original prior.

The [replication](../../scripts/run_v1_rank_check.R) samples counts as Poisson with gamma variation, simulates daily deaths and exits and uses a [separate count calculation](../../scripts/v1_rank_counts.c). Direct comparison to the R count routine differed by at most $9.75\times10^{-12}$ in log mass on the test vectors. One complete history was checked across all structural rows for both time partitions. Four [earlier synthetic histories](v1-audit/rank-replay.csv) reproduced their original training ranks to $5.0\times10^{-15}$. After inspecting the new ranks we [replayed](../../scripts/check_v1_rank_rows.R) the minima and maxima of growth ranks and their changes using the production R integrals. Five distinct histories gave [20 comparisons](v1-audit/rank-direct.csv) across both targets and partitions. The greatest absolute error in rank, mass below truth or mass at truth was below $6\times10^{-14}$.

This replication tests inference under the design prior. The [observed survey discrepancies](v1-hindcast-report.md) remain even if calibration under that prior is satisfactory.
