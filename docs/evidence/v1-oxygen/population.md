# How much does station selection change a population history?

*15 December 2026 · Phase 3C.3 · [design committed before population calculations](https://github.com/BWBrook/maugean-skate-pva/blob/40f150e06bd0576dd7a49fce8e14349d260c/docs/evidence/v1-oxygen/population-design.md)*

**The change in expected mature abundance after ten years ranged from −12.08% to +8.79% on the broad-layer grid and was zero under four hypotheses.** Under the reference juvenile oxygen response, using the same six stations at both depths lowered the mature endpoint by about 5%. Results depend on the response curve, depth bands and horizon. Differences in the WHA were larger and consistently negative across the juvenile settings. Neither panel has been validated as skate habitat. These comparisons show how a monitoring choice propagates through a model.

The [follow-up analysis](sensitivity/README.md) separates these changes by layer and tests how they compare with a common shift in oxygen across the same months.

## Paired comparison

The substitution bundles the station set, the treatment of repeat visits, the pairing of depths and the depths represented within each layer. We changed only the dissolved oxygen inputs from January 2014 through December 2023. Each comparison kept the same January 2014 population and the same demography, event history and movement rule. The [measured profiles](README.md) permit 120 complete months before recorded injection. The first alternative uses six fixed stations and the original layers, 5–15 m and below 15 m. A second uses bands centred at 10 and 20 m at the same stations. We excluded the 25 m panel because July 2019 was missing.

The table gives ranges for the 1 January 2024 mature population relative to the original profiles. The two productivity assumptions refer to reproduction in benign conditions. These are unweighted ranges over the [specified biological states](population-design.md), with no extra evidence favouring one over another. The number of grid points is arbitrary.

| Oxygen mechanism in the population process | Productivity | Six stations, broad layers | Six stations, 10 and 20 m |
|---|---|---:|---:|
| HE, egg survival | Higher | −3.02 to −1.45% | −1.39 to +0.19% |
| HE | Replacement | −2.90 to −1.39% | −1.30 to +0.16% |
| HJ, juvenile survival | Higher | −12.08 to +8.79% | −21.78 to +1.47% |
| HJ | Replacement | −11.73 to +5.74% | −20.98 to −0.68% |
| HX, egg survival with a dated mortality event | Higher | −3.17 to −1.45% | −1.50 to +0.32% |
| HX | Replacement | −3.18 to −1.39% | −1.45 to +0.33% |

H0, HA and HQ have no oxygen effect on population dynamics. Their populations were unchanged. Under HM, movement alone conserved the harbour totals. The WHA share of free swimmers changed by as much as −9.65 percentage points across the broad comparisons. In HJ, the change in WHA share ranged from −6.14 to −0.24 points. This refers to habitat use implied by the models. Catch shares would also depend on where and when nets were deployed.

![Relative changes, absolute changes and contributions from each model zone in the juvenile oxygen experiment](../../figures/v1-oxygen-population.png)

## Why the sign changes

A juvenile in HJ experiences a blend of 65% mid-layer and 35% deep oxygen saturation in its current zone. A logistic curve converts this to a survival multiplier, applied on the monthly scale to animals below age four. At the [reference midpoint](../../../data/parameter-evidence.csv) of 25% saturation, matching the six stations changes the mature population from 174.42 to 165.21 per 1,000 initial free swimmers at higher productivity (−5.28%) and 106.67 to 101.40 at replacement (−4.94%). At the highest midpoint of 52%, both populations are much smaller. At higher productivity, 17.06 becomes 18.56. The resulting 8.79% gain is 1.50 expected adults per thousand starting animals. At replacement, 12.23 becomes 12.93. Using 10 and 20 m bands instead changes these two differences to +0.25 and −0.08 animals respectively.

**Mean and spatial contributions.** For each layer and month we separated the change in the reference-weighted mean from the change in the spatial pattern. At the 25% midpoint with higher productivity, the decline separates into −1.79 from the mean and −3.63 from spatial contrasts, in units of 100 times the log ratio. At 52% the mean contribution falls to −28.50 while the spatial contribution rises to +36.92. These are averages over the two orders of substitution. Under this weighting convention, large opposing contributions leave a small net gain. The reference weights of 55/25/20 are a convention for this diagnostic. They are neither observed occupancy nor the basis of the separate equal-weight contrast restriction.

**Which zone accounts for this?** After seeing the sign change, we ran a further [exploratory calculation](../../../scripts/run_v1_zone_diagnostic.R). It substitutes the stations in one zone at a time in all six possible orders. The [table](zone-diagnostic.csv) records the mature counts from all eight combinations and the range of each zone's marginal contributions. The order-averaged changes below are absolute numbers per thousand starters at higher productivity for broad layers. They identify the input changed. Animals are free to move afterwards.

| Midpoint | Table Head | Swan Basin | WHA | Net |
|---|---:|---:|---:|---:|
| 25% | +0.04 | +0.45 | −9.69 | −9.21 |
| 37% | −1.13 | +3.13 | −16.71 | −14.71 |
| 52% | −0.93 | +4.95 | −2.52 | +1.50 |

Rounding accounts for small differences in the sums. The WHA contribution is negative and the Swan Basin contribution positive for every order, midpoint and productivity setting under both depth definitions. At 52% the Swan Basin contribution outweighs the other two in the broad comparison. The fixed panel has **one** deep-capable station in each of those two zones. This makes a direct test of which habitats are used particularly valuable. The same total can occur with different local exposure fields.

**Shared spatial pattern.** Finally we varied the spatial contrasts alone, preserving the original arithmetic mean across zones in each layer. Imposing the 0.75 relation shared by the unclipped, unperturbed O1–O4 structures changed mature abundance by +0.14% at the 25% juvenile midpoint with higher productivity, rising to +10.45% at the highest midpoint. Across HE and HX, changes from this constraint stayed below 1% in magnitude. This diagnostic only enforces a ratio. It omits the rest of the transport, temporal and stochastic assumptions.

## Numerical checks and files

- The [driver](../../../scripts/run_v1_oxygen_population.R) and [field substitutions](../../../R/v1_oxygen_population.R) used 360 central-calendar rows, six fields and three calendars. All 6,480 projections preserved the initial population and prior visits. End-of-period population and capsule totals matched the monthly ledger. Early and late calendars reproduced the central population quantities exactly. Serial repeats for one row per hypothesis agreed with parallel results.
- The [population table](population.csv) contains 2,160 distinct row and field combinations. Counts are per 1,000 free swimmers on 1 January 2014. `hatched` counts all hatches over the ten years. `wha_share` is a fraction. Join `component` and `state` to the [state table](../ckmr-freeze/state-probabilities.csv) using the `all` mapping and central calendar. These common-scale ratios do not use the 2014 Chao anchor.
- In the [686 ranges](population-summary.csv), `fixed` and `narrow` compare the two station panels. `level` and `spatial` are separate substitutions from the original field. `level_part` and `spatial_part` average both orders. These parts sum to the log change multiplied by 100 for counts and the change in percentage points for the WHA share. `shared` is the contrast restriction.
- A [separate table check](../../../scripts/summarise_v1_oxygen_population.R) reconstructs effects from the saved counts. The exploratory diagnostic ran 480 projections directly from the monthly ledger and repeated both original endpoints. The bits of `n_000` through `n_111` select the station substitution for Table Head, Swan Basin and WHA in that order. Each row includes all three mean contributions and their minima and maxima over orders.

These are deterministic conditional expectations. There is no Monte Carlo sampling error attached to the ranges. Uncertainty about exposure, process response, movement and productivity remains. This exercise used no monitoring outcomes to refit the hypotheses. It changes none of the [frozen predictions](../ckmr-freeze/README.md).

[Reproduction guide](../v1-reproduction.md) · [Oxygen diagnostic](README.md) · [Individual replays](../v1-handoff/README.md)
