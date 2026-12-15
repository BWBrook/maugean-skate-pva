# Is the oxygen model ready for intervention comparisons?

*15 December 2026 · Phase 3C.3 · exploratory diagnostics after the historical analysis*

**The choice of monitoring stations changes the oxygen exposure assigned to the WHA.** The largest effect in the reference egg calculation is a fall of 9.07 percentage points in expected hatching for the November 2022 to May 2023 exposure window. The oxygen models also share a strong spatial constraint, and their flux accounting cannot establish what a skate encounters. Retain alternative exposures and test the connection to occupied habitat before ranking actions.

![Oxygen contrasts in three pairs of zones on 58 days, and the difference in modelled hatching in the WHA](../../figures/v1-oxygen.png)

## 1. What the monitoring stations represent

The [August 2024 EPA Tasmania BEMP workbook](https://epa.tas.gov.au/Documents/Macquarie_Harbour_BEMP_data_as_at_13August2024.xlsx) includes direct oxygen saturation measurements. The [extraction script](../../../scripts/match_v1_profiles.py) checks the [source checksum](../../../data/source-manifest.csv), uses the same cast screening as the hindcast and reproduces all 1,296 monthly zone and layer values for 2012–23 at the published three-decimal precision. The [original series](../../../data/historical-forcing-monthly-2011-2025.csv) records no injected oxygen in those 144 complete months. Other pressures may be present.

A station in shallow water cannot contribute a deep profile. Of the 14 stations, six reached at least 21 m and the same six reached 26 m. These cover four sites in the Table Head zone, one in Swan Basin and one in the World Heritage Area (WHA). The [matched sample](matched-profiles.csv) keeps both layers at those same stations. Daily comparisons require all six on the same day. Monthly comparisons allow dates to vary between stations, but each station must have both layers on the same day. Within each band take the median per station and day, then the median per station if several days qualify, then the median across the fixed stations in each zone. The full monthly series uses all available station-day profiles in each band.

The [physical models](../../../R/harbour_physics.R) nominally differ in plume spread, oxygen demand and recharge. At a uniform start with no injection, **all four** attach the same zone anomaly to both layers. For any two zones the difference at 5–15 m must be 0.75 times the difference below 15 m. Limiting saturation to 0–100% can weaken that ratio but cannot reverse the order. [Synthetic runs](synthetic.csv) on identical 144-month inputs confirm the ratio to within $3\times10^{-14}$ percentage points. Neither spatially heterogeneous initial deep inventories nor previous plume carryover are covered by this identity.

Across the three zone pairs, count a reversal if the differences have opposite signs and **both** exceed five saturation points in magnitude. This descriptive screen has no sampling error model. The [full table](contrasts.csv) also reports thresholds of zero, two and ten points. Pairs on one day are dependent. The residual is the difference at 5–15 m minus 0.75 times the deep difference.

| Comparison | Periods | Pairs over threshold | Reversed pairs | Periods with a reversal | Median absolute residual, all pairs (points) |
|---|---:|---:|---:|---:|---:|
| Original monthly series | 144 | 201 | 94 | 64 | 8.50 |
| Original series in the matched months | 58 | 80 | 27 | 18 | 8.04 |
| All available stations on the matched days | 58 | 82 | 17 | 14 | 7.09 |
| Same six, original layers on those days | 58 | 130 | 3 | 2 | 5.58 |
| Same six, 10 and 20 m, each ±1 m | 58 | 127 | 5 | 3 | 5.55 |
| Same six, 10 and 25 m, each ±1 m | 58 | 131 | 3 | 2 | 6.62 |

Matching stations explains much of the apparent disagreement on those dates. The contrast ratio remains restrictive. Matching both layers on a single cast can itself reduce reversals. A median absolute residual above five points could reflect genuine spatial structure, sampling, or both. A station median on one day is an imperfect measure of exposure over a month. The 58 days disproportionately represent later years. Using all 121 months with complete broad-layer coverage of the six stations, 10 had large reversals, compared with 48 for the original summaries on those months. None of these contrasts establishes which sites skates or eggs occupied.

## 2. Does the choice affect a biological prediction?

The six-station broad panel covers December 2013 to December 2023 without a monthly gap. The [dose calculation](../../../R/v1_oxygen.R) follows a stationary cohort through seven consecutive measured months. It multiplies survival within each layer, then mixes the layer probabilities. It uses the [reference inputs](../../../data/parameter-evidence.csv) of 55% benign hatching, a 32% saturation response midpoint and half the eggs at depth. The calculations have no fitted station weights. The juvenile column uses the separate HJ oxygen multiplier across 12 consecutive months in the same zone. It excludes ordinary survival and fishing mortality.

| Zone | Mean hatch probability, original → six | Mean juvenile multiplier, original → six |
|---|---:|---:|
| Table Head | 38.52 → 39.06% | 0.988 → 0.988 |
| Swan Basin | 46.72 → 47.06% | 0.995 → 0.998 |
| WHA | 35.67 → 30.60% | 0.958 → 0.896 |

The [115 overlapping windows per zone](hatch.csv) all give lower hatch probability in the WHA after matching. Varying the assumed deep share from 15% to 85% gives mean WHA differences of −4.30 to −5.85 points. A second spatial comparison keeps the original arithmetic mean in each month and layer and finds the closest field in squared error satisfying the 0.75 contrast rule and saturation bounds. Across the three zones with equal weight, the mean signed difference in hatching is −0.013 points, yet the mean absolute difference is 1.47 points. Local errors can cancel. This projection isolates one constraint of the equations. It can retain persistent spatial differences through time, whereas the simulator uses fixed loadings on zero-mean anomalies. A small effect of the isolated ratio cannot validate the full O4 process.

The [sensitivity table](dose-summary.csv) includes the fixed depth bands and 110 complete juvenile windows per zone for the broad panel. July 2019 is missing from the monthly 25 m comparison, so every window crossing it is excluded on both sides. Windows share many months. Their number gives coverage, not independent replication. Biological curves remain assumptions, and using a single deep WHA station could itself misrepresent the zone. In the [population experiment](population.md), switching to paired profiles at six stations reduced expected mature numbers by about 5% over ten years with the reference juvenile response. Other responses gave different results. The [layer and season analysis](sensitivity/README.md) separates changes in station weighting, depth pairing and station choice.

## 3. Two corrections to the physical interpretation

**A flux fraction depends on its denominator and location.** At equilibrium in O3 and O4 with unchanged farm load, let $I$ be nominal injection, $D$ the reference daily farm demand, $\eta$ retained fraction and $w$ habitat overlap. With $q=\eta I/D$, the effective deep fraction in the model is

$$f=0.70 wq/(1+0.25q), \qquad f_z=f\,p_z/v_z.$$

Here $p_z$ and $v_z$ denote the stipulated plume and volume shares. The [earlier 44.8% ceiling](../v0-verification-report.md#environmental-coupling) applies to the whole deep volume for $I=D$. For this arithmetic the 0.75 factor is treated as independent retention. Its interpretation is revisited below. Default plume shares are 70/15/15, versus assumed volumes of 55/25/20. The most favourable combination in the table uses $\eta=1$ and $w=0.80$. Injection is fixed at 10.3 tonnes per day.

| Demand basis (t/day) | Efficiency and overlap | Basin | Table Head | Swan Basin | WHA |
|---|---|---:|---:|---:|---:|
| 10.3 | 0.75 and 0.35 | 15.47% | 19.69% | 9.28% | 11.61% |
| 10.3 | 1.00 and 0.80 | 44.80% | 57.02% | 26.88% | 33.60% |
| 4.85 | 0.75 and 0.35 | 27.91% | 35.52% | 16.75% | 20.93% |
| 4.85 | 1.00 and 0.80 | 77.68% | 98.87% | 46.61% | 58.26% |

The [12 equilibrium checks](offset.csv) hold temperature, recharge and sediment state constant. They recover the local fractions independently as half the ratio of the deep saturation increment from injection to that from a 50% load cut. This agrees with the expression above within $1.4\times10^{-13}$ for O3 and for O4 with recharge open and closed. Direct supply has no mid-layer effect in those equations. The earlier inference of universal dominance by a 50% cut was incorrect. The accounting bases differ. The table tests model algebra and yields no biological ranking.

**The conserved deep inventory and local exposures are different quantities.** In one controlled O4 step, increasing only the basin anomaly by one standard unit raises the volume-weighted deep exposure from 27.34 to 34.83% saturation. The [transport inventory](inventory.csv) remains 1,488.64 tonnes in both cases. Reading the second field as a bulk concentration would imply about 408 extra tonnes outside that budget. The extra terms currently describe stochastic exposure departures applied after transport. If interpreted as changes in bulk water, they would require matching fluxes. If interpreted as local habitat variation, they need support from local records including the [logger discrepancies](../v1-historical-data.md).

## 4. What else changes when the demand assumption changes?

The [follow-up tests](../../../scripts/check_v1_physical_scope.R) answer a question raised in [independent review](../phase3c-review.md#independent-review-of-the-transition-to-individuals-and-future-exposure). The O4 mixing rate is set from

$k_{\rm mix} = \frac{D}{M_{\rm sat}\,\alpha (C_{\rm pre}-C_{\rm degraded})/100}.$

At 15°C the assumed deep volume holds 5,444.26 tonnes at saturation. The reference farm-attributable drop is $0.70(55-28)=18.9$ saturation points. Thus changing $D$ also changes mixing. Two runs starting at different inventories under otherwise identical conditions recover the [following times and responses](physical-scope.csv). The gains are changes in deep saturation points at equilibrium after halving the assumed source demand.

| Assumed demand (t/day) | Closed relaxation (days) | Gain, closed | Open relaxation (days) | Gain, open |
|---|---:|---:|---:|---:|
| 10.30 | 99.90 | 9.45 | 35.70 | 3.38 |
| 4.85 | 212.16 | 9.45 | 44.03 | 1.96 |

With recharge closed the imposed drop fixes the equilibrium response to a fractional reduction under either demand assumption. With recharge open the additional rate of 0.018 per day changes the response. Independent evidence on exchange or tracer residence time would be needed to separate the loading and mixing assumptions. Neither the two demand definitions nor the imposed mixing times are interchangeable estimates of the same process.

Two further qualifications matter for the interpretation of section 3.

- The [parameter table](../../../data/parameter-evidence.csv) describes 0.75 as an **aggregate O1 efficiency**. O3 and O4 also impose a microbial loss, a diminishing return and a habitat overlap. Applying 0.75 without a separate physical definition could count losses twice. The legacy cases check the implemented equations. With the extra retention term set to one and only the explicit losses at overlap 0.35, the basin ratio at equal injection and demand rises from 15.47% to 19.60%. Neither value has been validated as habitat benefit.
- The ratio can exceed one locally. At 14 t/day injection, 4.85 t/day reference demand, unit retention and overlap 0.80, the Table Head flux ratio reaches 1.195. O3 caps the modelled load reduction at 1. O4 retains the extra oxygen while its physical bounds permit. Neither supplies oxygen directly to the mid-layer in this model. In contrast, a load change affects both layers. Any comparison would inherit that asymmetry before applying egg or juvenile responses.

[Reproduction](../v1-reproduction.md) · [Executable checks](../../../scripts/check_v1_oxygen.R) · [Oxygen source and site definitions](../../../data/README.md)
