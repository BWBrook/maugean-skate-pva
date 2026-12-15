# What the six surveys tell us about Maugean skate

*15 December 2026 · V1 technical assessment · Macquarie Harbour*

**The first year of higher catch rates is evident across the seasons sampled in common. The later high catches depend strongly on spring.** The models underestimated all three later counts at their medians. A constant catch rate with variable annual counts predicted the three counts better than any of the seven biological hypotheses. The surveys provide little independent support for transferring the high mortality seen in tagged animals to the whole population.

The [locked projections](ckmr-freeze/README.md) lean towards a decline in adults between 2014 and 2024. Its probability changes substantially with a choice about benign reproduction. The absolute scale depends on which skates the 2014 estimate represented. **Keep the two abundance interpretations separate and leave management actions unranked.** The most useful next data are the individual net deployments, including the zeros, with the lengths taken from each catch.

## 1. What the forecast missed

We used surveys in 2014, 2021 and 2022, the 2018–19 tag histories and observed environmental and survey predictors. We [committed the forecasts](v1-forecast/README.md) before scoring 2023–25. Those three response records were absent from the training run. The published history had informed model design, so the comparison is retrospective. The [protocol](v1-conditional-protocol.md) describes the monthly projection and the 616,410 combinations of biological and survey assumptions.

| Filtered net catches | 2023 | 2024 | 2025 |
|---|---:|---:|---:|
| Observed | 57 | 101 | 105 |
| Conditional mixture, median | 36 | 30 | 41 |
| Central 95% interval | 6–169 | 4–173 | 7–220 |
| WHA among WHA and Table Head, observed | 22/52 | 47/99 | 46/93 |
| WHA at the same sample sizes, median | 13 | 25 | 24 |

All three counts reached or exceeded the mixture's 75th percentile. The wide intervals covered them all. The [probability of a rebound](v1-forecast/rebound.csv) was 9.13% ± 0.08 percentage points of Monte Carlo SE, compared with 17.65% ± 0.10 for the constant rate and 7.93% ± 0.06 for the log-rate random walk. This event required a higher filtered catch per nominal net-hour than 2022 in all three years, with 2024 also at least as high as 2014. WHA is the World Heritage Area. Unknown effort by site prevents interpreting its rising catch share as a direct measure of movement.

![Three later counts against three forecast distributions, with results of refitted checks by hypothesis](../figures/v1-hindcast.png)

The constant rate gave the three-count block **2.09 times** the mixture's probability. The mixture gave it 1.12 times that of the random walk. On counts and small-fish composition together, the adult-event model HA and neutral H0 differed by just 0.029 log units. The [scores](v1-hindcast/scores.csv) compare like responses. A single three-year block gives little basis for choosing between mechanisms.

All seven hypotheses failed the [fixed reference check](v1-hindcast/gof/tests.csv), with six distinct response distributions. Neutral H0 and movement HM coincide under equal site effort. The five hypotheses without additional adult mortality share a large tag discrepancy of 23.74. In HA and the mixed model HX several smaller discrepancies add up. Their refitted tail probabilities were 0.0214 ± 0.0020 and 0.0246 ± 0.0022 MCSE, respectively, with 4,999 simulations each. Both avoided rejection under greater survey variation or a January–July event. With surveys alone, only the availability model HQ avoided rejection under the reference law. These fixed-law tests leave the adequacy of the integrated mixture open.

## 2. What was lost in the annual summaries

The next two checks were developed after scoring, using [Woolley, Moreno & Semmens (2026), Figures 2 and 9](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf). They reuse the surveyed animals. No further likelihood or hypothesis test was added.

![Winter and spring catch rates change in opposite directions after 2023. Too many of the larger females are predicted to be below 700 mm.](../figures/v1-surveys.png)

**Season.** Between 2022 and 2023, catch per net-hour rose 2.22-fold in autumn, 2.31-fold in winter and 4.58-fold in spring. Any common set of nonnegative seasonal weights gives a rise. By 2024 winter catch had fallen to 0.66 times its 2022 value while spring rose 11.21-fold. Giving winter and spring equal weight yields a 2024 to 2022 ratio of **2.56**, against **5.99** from annual filtered counts divided by nominal net-hours. These are different summaries. Neither standardises within-season locations or actual soak times.

The comparison with 2014 is especially sensitive. In 2024 the catch was 0.67 times the 2014 value per deployment, 1.20 times per nominal net-hour, or 0.93 times under equal winter and spring weights. In the last comparison 2024 overtakes 2014 once the assigned spring weight exceeds 60.9%. The [seasonal ratios](v1-diagnostics/seasonal-ratios.csv) are descriptive. The published seasonal means have sampling error.

**Length.** The fitted composition term counts skates below 600 mm across both sexes. To see which lengths it missed, we conditioned on the reported class and sex totals and examined lengths *within* each class. Among females at least 600 mm, the fraction measuring less than 700 mm was below the fitted mean in every year. It was below the smallest expected fraction across the original grid in five of six. In 2025, 4–7 of 47 females were in this range. The mixture expected 42.9%, rising to 44.7% with 10% length variation at age and the same fitted weights.

In 2022, **four of five** males below 600 mm were below 400 mm. The fitted mean fraction was 0.24%, and even the largest expectation was 37.9%. Only five animals contribute, and these contrasts were chosen after inspection. The [bounds and model expectations](v1-diagnostics/README.md#lengths-within-the-two-size-classes) describe digitisation and model differences. They exclude sampling error. A recruitment pulse, size- and sex-specific capture, growth assumptions and the distribution of fishing effort remain possible contributors.

**Sample inclusion.** If the classified fish from filtered sets are a subset of the Figure 2 sample, only [four allocations](v1-diagnostics/README.md#can-the-two-size-samples-be-reconciled) of the extra measurements agree with both annual catch totals and the pooled size counts. Recalculating the full fit under each moves the decline probability by at most 0.20 percentage points.

## 3. What the tagged animals add

The [dated record](v1-historical-data.md) contains 11 assumed deaths among 25 tagged skates. With independent censoring and background annual survival 0.695, the estimated cumulative excess loss is 0.287 over January–April or 0.441 over January–July. These windows reflect known event dates. A constant excess hazard across the observation year gives 0.396. This single record cannot separate a short episode, persistently lower survival and a tagging or classification effect.

Only HA and HX can add mortality to the tagged animals in the original comparison. Their [combined weight](v1-hindcast/evidence.csv) starts at 33.3%, reaches 26.8% with the six surveys alone, 98.0% with tags alone and 97.5% with both. With a year-round hazard the joint weight falls to 80.4%.

Two [post-lock comparisons](v1-diagnostics/README.md#what-evidence-supports-a-shared-mortality-event) test the meaning of that contrast.

- Within HA and HX, sharing an event between tagged animals and the population has only 1.12 and 1.14 times the evidence of independent events. Relative to excess mortality confined to tagged animals, the corresponding ratios are **0.75 and 0.76**. These results give little support for extrapolating the tag record.
- When all five distinguishable families can share excess mortality, their weights lie between **14.8% and 24.3%**, from 20% each. The monitoring record leaves egg, juvenile and availability responses poorly separated.

## 4. What the adult forecasts depend on

![Mean mature abundance under both 2014 scale assumptions, and contributions of two productivity regimes to the probability of decline](../figures/v1-conditioning.png)

**Abundance.** In the [external prediction archive](ckmr-freeze/README.md), the median arithmetic mean over eleven 1 November censuses in 2014–24 is **359** mature skates (central 90% interval 213–606) if the 2014 estimate of 3,177 covers all free swimmers. It is **1,604** (905–2,962) if it covers skates ≥550 mm. That cutoff approximates uncertain inclusion. The survey likelihoods are identical. The original abundance estimate supplies 97.6% and 75.9% of the within-interpretation variance on the log scale.

**Trend.** Let $\lambda=(N_{2024}/N_{2014})^{1/10}$ for mature animals. In the original model every trajectory at benign replacement declines after the historical hazards are applied. That setting contributes 76.3 percentage points to the pooled 82.4% probability of decline. At the higher productivity setting, the conditional probability is 25.4%, contributing the other 6.0 points. The full-history evidence favours replacement 3.23 to one, down from 7.93 to one in training. The later surveys moved support towards higher productivity.

| Productivity support | Median annual rate (central 90%) | Probability below 1 | Probability below 0.95 |
|---|---:|---:|---:|
| Two endpoints, original prediction | 0.971 (0.904–1.067) | 82.4% | 29.7% |
| Nine levels, equal log spacing and weight | 0.982 (0.921–1.046) | 69.5% | 18.9% |
| Seventeen levels, same rule | 0.983 (0.923–1.046) | 68.6% | 18.2% |
| Seventeen levels, weight proportional to hatch probability | 0.988 (0.926–1.051) | 63.5% | 15.8% |

The [additional runs](v1-diagnostics/graded.csv) fill the gap between replacement and 1.97 daughters per female by varying benign hatch probability. They show sensitivity to the assumed distribution of productivity. They do not establish wild egg survival. All four specifications put more mass on decline than increase, with appreciable support for both directions.

**Survival.** The original forecast of 0.638 (0.619–0.656) is a risk-weighted annual probability across ten intervals with losses at the age cap. Across [separate structural checks](v1-hindcast/stress/structural.csv) the HA and HX medians range from 0.591 to 0.676. The narrow conditional interval omits much of the uncertainty about longevity. A constant adult survival parameter may measure a different quantity.

## 5. Consequences for the next analysis

1. Recover deployment-level effort and zeros, inspect common support in time, location, depth, gear and soak, and link sex and length to those same sets. The [survey design](v1-survey-design.md) specifies the minimum data and fallback if only aggregates can be released.
2. Preserve the [external comparison](ckmr-preregistration-lock.md) exactly as recorded. Compare only compatible quantities after documenting their definitions and any prior exposure. No external estimate entered this assessment.
3. Use the [synthetic experiments](v1-synthetic-recovery-report.md) to distinguish numerical performance under the model from its ability to explain the observed lengths and seasons. The expectation model omits demographic variation and conditions on measured oxygen. Its family weights cannot determine the response to oxygenation, farming changes or releases.

[Independent reviews](phase3c-review.md) · [Forecast and score files](v1-hindcast/README.md) · [Post-lock evidence](v1-diagnostics/README.md) · [Reproduction](v1-reproduction.md)
