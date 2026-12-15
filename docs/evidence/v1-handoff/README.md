# Carrying the hindcast into the individual model

*15 December 2026 · Phase 3C.3 · [design recorded before the experiment](../v1-handoff-design.md)*

**Keep the population history.** A fresh stable population of the same size can change the number of mature females by a fifth before any intervention takes place. We can instead start the individual model with the animals and eggs implied by each history. All 3,072 one-year replays reconciled. The largest difference between observed and expected means was 2.69 Monte Carlo standard errors.

## What would a fresh start change?

At 1 January 2026, compare each reconstructed population with the benign stable distribution at its own productivity and the same free-swimming abundance. For each quantity calculate 100 × (stable / reconstructed − 1) within the state. The table uses the original joint monitoring and telemetry weights from the [archived predictions](../ckmr-freeze/README.md). Both abundance mappings give the same percentages because scale cancels.

| Quantity | Median change | Central 90% across states | Weight with absolute change above 10% |
|---|---:|---:|---:|
| Mature females | +0.75% | −18.83 to +3.94% | 14.35% |
| Animals younger than four | −1.10% | −2.21 to +2.49% | 0% |
| Animals in the WHA | +3.94% | 0 to +10.83% | 12.13% |
| Incubating eggs | +3.66% | −1.13 to +8.08% | 0.62% |

The difference in mature females exceeds 10% in states with 26.0% of the conditional weight at higher productivity and 10.7% at replacement. Across the mixture, the two means are 60.94 mature females per thousand reconstructed free swimmers and 59.38 after a reset. The mean decreases even though the median percentage change is slightly positive. A few histories have comparatively large deficits after the reset. The [summary](reset-summary.csv) also gives the prior and survey-only distributions. As an additional diagnostic, `potential_hatch` counts expected hatches from eggs already present if they experienced benign conditions from that date onward.

The [restart calculation](../../../scripts/run_v1_restart.R) recovered all 1,080 pairs of [state records](../ckmr-freeze/state-probabilities.csv) under both definitions of the 2014 abundance scale. The maximum error across six stored demographic quantities was $4.89\times10^{-15}$. The [restart table](restart.csv) gives quantities per free swimmer, keyed by `component` and `state`. Observation calendars give identical population proportions for the same biological history. The archived weights describe a conditional historical analysis with [known predictive limitations](../v1-hindcast-report.md). They do not assign probabilities to intervention effects.

## Did the individual simulation retain that history?

The [replay](../../../scripts/run_v1_handoff.R) used [12 combinations](design.csv) of productivity, biological response, event timing and start date. Each starts with 3,177 free swimmers as a common test size. This choice carries no claim about population size on the start date. The first ten start on 1 November 2018, the last two on 1 November 2024. Each case has 256 independently rounded initial states and demographic streams.

- The [reconstruction](../../../R/v1_handoff.R) records each month using extra zero-weight observations. It checks the original observations, scale denominators, November censuses and monthly totals. Maturity follows cumulative transition probabilities because survival and movement within age, sex and zone are independent of maturity in this grid.
- Each egg cohort retains its age since laying, zone, depth and cumulative exposure. A cohort laid at the end of the previous month still has all seven months of risk ahead. Historical oxygen enters once. A prescribed event replaces a second random catastrophe. HM uses a transition matrix that changes with monthly oxygen via the native [destination callback](../../openpva-v2.5-backlog.md#v25-06--movement-matrices-that-change-during-a-run).
- Randomised systematic rounding uses separate origins for animals and eggs. It gives integer counts with the correct marginal expectations and keeps the free-swimmer total exact. The [boundary tests](../../../scripts/check_v1_handoff.R) integrate the rounding rule over its discontinuities. Individuals already mature at the boundary are marked by their initial identifiers. Later maturation and hatching cannot add to that group.
- Each run reconciled free swimmers and capsules through all 12 monthly steps, including the first transfer. Bathurst remained empty. Repeating the first replicate of every case serially reproduced all recorded values from the parallel runs.

The [integer outputs](replicates.csv) record six quantities at months 4, 7 and 12 plus surviving marked adults, eggs laid and hatches at month 12. The [252 comparisons](summary.csv) use the between-run standard deviation divided by 16 as the Monte Carlo SE. The largest standardised discrepancy was for WHA abundance after a year at replacement under H0, mean 619.30 ± 1.64 against 623.72. The largest proportional error was 0.973% in remaining eggs. The largest absolute error for marked survivors was 0.91 animal. No discrepancy exceeded the predeclared 4.5 SE investigation threshold. These correlated checks concern expected counts over one year.

## Limits of the transfer

Rounding expected counts preserves neither variance from earlier demographic events nor their family correlations. Eggs laid before the boundary have unknown parent identifiers. A pedigree, mating, density regulation and a captive source would require additional assumptions. This experiment cannot establish extinction risk or calendar-specific environmental forecasts.

The original seasonal simulator starts on **1 November**. Eight replicated tests used that date with benign conditions or the uncalibrated O4 process and retained the supplied initial animals, capsules and both productivity schedules. The fixture rejects January starts. The January inventory above is a dated historical boundary. Continuing it requires a calendar aligned to January, a separate model of future exposure and an explicit decision about which biological responses apply. The original O4 simulator turns on oxygen effects across stages that were separate hypotheses in the hindcast.

[Reproduce the calculations](../v1-reproduction.md) · [Recompute the tables from the archived outputs](../../../scripts/summarise_v1_handoff.R)
