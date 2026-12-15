# Which oxygen measurements drive the population calculation?

*15 December 2026 · Phase 3C.3 · [design](../exposure-design.md) committed before these projections · [review](../../phase3c-review.md)*

**We cannot select one monitoring site from these results.** Across the historical panels under the original juvenile equation, the largest modelled response occurs in November–April at mid-depth. The equation gives that layer more weight by construction. The zone changes with the station set and response curve. When oxygen affects egg survival, the season and layer can both change. Under four other hypotheses, changing oxygen leaves harbour-wide mature abundance unchanged.

The most useful distinction for field work is between water sampled by a monitoring station and water occupied by juveniles or eggs. The [preceding analysis](../population.md) showed that changing the station set can shift expected mature abundance by several percent over a decade. Here we separate the inputs responsible for that shift, then ask how the model would respond to a common change at each place and time.

## Which part of the station change matters?

We used January 2014 to December 2023. For each of 360 biological histories, the starting population, fishing and acute mortality schedules stayed the same across all 228 oxygen fields. The [sampling table](../sampling-support.csv) distinguishes station-days from stations. Typical numbers contributing to each monthly median were as follows.

| Aggregation | Table Head, mid / deep | Swan Basin, mid / deep | World Heritage Area (WHA), mid / deep |
|---|---:|---:|---:|
| Count each station once per layer | 7 / 5 | 2 / 1 | 4 / 2 |
| Require profiles in both layers on a common day at each station | 5 / 5 | 1 / 1 | 2 / 2 |
| Keep the same six stations with deep coverage throughout | 4 / 4 | 1 / 1 | 1 / 1 |

The mid-layer is 5–15 m, the deep layer below 15 m. The numbers are medians over 120 months. The original pool contains 14 stations. The [changes in measured saturation](support-changes.csv) arise when the mid-layer estimate excludes profiles lacking a paired deeper observation. The WHA mid-layer mean drops from 68.35% to 58.08% on pairing and to 56.72% on restricting to six stations. Swan Basin moves in the opposite direction, from 68.29% to 73.62% on pairing. Its deep series stays identical.

Consider the juvenile survival model (HJ) at the reference response midpoint of 25% saturation and higher productivity. Counts below are **expected mature animals on 1 January 2024 per 1,000 free swimmers on 1 January 2014**. The [successive steps](sampling-count.csv) take the endpoint from 174.42 to 165.21.

| Change in how the exposure is assigned | Layer-month-zone values changed out of 720 | Increment in the mature endpoint |
|---|---:|---:|
| Restore full precision to pooled station-day medians | 1 | <0.00001 |
| Give each station equal weight within the month | 8 | +0.00033 |
| Require both layers at a station on the same day | 326 | −8.67 |
| Retain the six fixed stations | 473 | −0.54 |

Most of the decrease occurs **before** restricting the sample to six stations. At higher midpoints the steps can oppose each other. At 37% the last two increments are −18.49 and +3.77. At 52% they are +0.37 and +1.11. This ordered comparison cannot separate station location from the depths available at that location.

### Which layer changed the WHA result?

We substituted the six-station inputs in every combination of three zones and two layers. At the 25% midpoint, replacing only the WHA mid-layer reduces the mature endpoint by 8.32 per thousand starters. Replacing only the deep layer reduces it by 0.25. Changing both reduces it by 9.69. Their joint effect is 1.12 mature skates per 1,000 starters more negative than the sum of the separate effects.

Averaging each layer's increment over all 720 orders of substitution assigns −8.88 to the WHA mid-layer and −0.81 to WHA deep water. The mid-layer increment ranges from −9.47 to −8.30 over the different preceding changes. The [earlier three-zone calculation](../zone-diagnostic.csv) changed the two depths in a zone together. Contributions can differ slightly when the two depths can enter separately. The [six-layer calculation](layers-count.csv) sums to the same full change. Across all 30 HJ histories the WHA mid-layer contribution exceeds the deep contribution in magnitude. That occurs in only 8 of the 22 egg-only histories on the [annual log scale](layers-log.csv).

### How much could one station matter?

Using each of the four Table Head stations alone, keeping the two other zones fixed, gives changes from −12.19 to +2.48 per thousand at the same reference setting. The resulting span of 14.67 exceeds the 9.69 change from replacing both WHA series. Even the largest absolute departure from the Table Head median exceeds the WHA change in every oxygen-responsive history. This is a comparison of magnitudes across zones with different population shares. It does not estimate uncertainty for the WHA.

The [median monthly range](station-spreads.csv) across those four stations was 10.83 saturation points at 5–15 m and 11.10 points below 15 m. The range exceeded the absolute difference between the original and fixed WHA profiles in 62 and 86 of the 120 months respectively. The data do not show whether a single deep station or a wider pool represents the water used by skates.

## Changing oxygen by the same amount

We shifted one zone, layer and season for 60 months spread over ten years. The warm season runs from November through April. For a perturbed mature endpoint $M'$ and its unperturbed value $M$, we report $10 \log(M'/M)$. These **annual log points** are 100 times the change in annualised log growth over this decade. One point corresponds to multiplying the annual finite growth factor by $\exp(0.01)$, approximately a 1% increase. The January starting population cancels in a paired contrast. This calculation does not estimate long-run stochastic growth.

The symmetric response is half the difference between the positive and negative shifts. For each history we compared all 12 combinations of zone, layer and season. The two-point changes fit within 0–100% everywhere. For the five-point changes we used a common smaller increment of either sign in [three of 720 cells](../exposure-design.md). We repeated the calculation with the original stations, six stations with broad layers, and the same six with 10 and 20 m bands (each ±1 m).

| Biological mechanism | Histories | Largest symmetric response within a history and panel, range at five points | Histories changing leading cell across panels | Direction changes within history and panel |
|---|---:|---:|---:|---:|
| H0, HA, HQ, HM | 92 | 0 | No response | No response |
| HE, egg survival | 22 | 0.106–0.243 | 14 / 22 | 20 / 66 |
| HJ, juvenile survival | 30 | 0.015–1.745 | 6 / 30 | 9 / 90 |
| HX, egg survival with an acute adult hazard | 216 | 0.126–0.263 | 124 / 216 | 196 / 648 |

A direction change means the largest increase and largest decrease occur in different cells. At two versus five points the leading symmetric cell changed in just 5 of the 804 responsive history and panel combinations. These are counts of grid entries. They carry no frequencies of occurrence in the harbour. Some HX histories coincide with HE at zero excess mortality. HM redistributes animals without changing population totals.

**An example of the scale.** At the 25% juvenile midpoint and higher productivity, the original profiles give the largest response in Table Head in the warm mid-layer (+0.094, −0.169 annual log points). Both six-station panels place it in the WHA (+0.232, −0.302 with broad layers and +0.245, −0.309 with narrow bands). The full switches of sampling panel themselves give −0.542 and −0.821 points. Across the HJ comparisons the broad switch exceeds the largest single-cell symmetric response in magnitude in 62 of 90 cases and the narrow switch in 78 of 90. For HE these counts are 24 and zero out of 66. These counts compare scales of variation. The switches change many cells throughout the year and use the original profiles as their common reference. The single-cell changes cover one season and use each of the three backgrounds in turn. Neither comparison estimates a distribution of measurement error.

**Sensitivity to direction and joint shifts.** The [signed results](leading.csv) show why a linear approximation can mislead. For the leading cell at five points, the maximum absolute sum of the two log changes divided by their difference is 28.3% for HJ and 20.4% for the egg models. Shifting all cells together departs from adding the separate responses by up to 0.842 annual log points under HJ and 0.0152 under HE or HX. Relative to the larger of the two absolute changes, discrepancies reach 18.0% and 1.94% respectively. The maxima need not refer to the same histories.

## Does the seasonal pattern survive a change in depth weights?

The [juvenile equation](../../../../R/historical_v1.R) transforms $0.65\,O_{\rm mid} + 0.35\,O_{\rm deep}$ through a monotone survival curve. Equal changes in mid-layer saturation have 1.86 times the effect on this input as changes at depth. Even the small shared truncation of the five-point shifts preserves this ordering. A larger mid-layer response in matched cells is built in. The two egg models instead expose a capsule to one depth throughout development. They often respond most to cool-season deep water at Table Head. Neither model provides observations of depth use.

We therefore ran a separate [exploratory control](depth-design.md) on HJ. The [original design](../exposure-design.md) was deposited in `75833c7`. After seeing its results, we deposited those results and the new control design in `a9270b9`, before running the control. We shifted **both layers together** by two saturation points in either direction at each zone and season. This changes the blended index by two points whether the mid-layer weight is 0.65, 0.50 or 0.35. The warm and cool comparisons use the strongest zone in each season, which may be a different zone.

![The zone with the largest juvenile response depends on the midpoint, depth weights and monitored profiles. The strongest warm-season response exceeds the strongest cool-season response in all tested combinations.](../../../figures/v1-exposure.png)

In all 270 comparisons, the strongest response was in **November–April**. This held separately for increases and decreases. Across the [full grid](depth-seasons.csv) the warm to cool ratio of symmetric maxima varied from 1.07 to 4.05. Differences ranged from 0.005 to 0.448 annual log points. The low end occurred at a 10% midpoint with the original profiles, the high end at 43% with the narrow bands. Both used higher productivity and the original weights. A 0.005-point difference amounts to about 0.05% on the ten-year endpoint scale.

HJ uses the same dose curve every month, with fixed slope and floor. It specifies no seasonal physiology. Different depth weights alter where the monthly blended values lie on that curve. Demographic timing matters too. A late change in hatching can affect young animals that have no time to mature by the endpoint. The egg models here give newly laid eggs a fixed deep share of 0.50. The [timing study](timing/README.md) tested those assumptions. The largest HJ response still fell in the warm season in all 270 settings when oxygen was held constant within each year. The gap narrowed in every case. Exchanging the two halves of the oxygen record then put the largest response in the cool season in all 270 settings. Changing the share of eggs laid in deep water switched the leading season in 52 of the 66 egg-only comparisons.

The leading zone changed in 20 of 30 histories when we varied depth weights and sampling panels. Changing only the depth weights changed the leading zone in 39 of 90 history and panel combinations. For example, with the six broad profiles and a 25% midpoint, the WHA led at 65% mid-layer weight and Table Head at 35%. The pattern within a single zone can also differ from the comparison across zones. The cool-season symmetric response exceeded the warm one in 13 of 270 cases at Table Head, 28 at Swan Basin and 45 in the WHA. Keeping observations in both seasons is important.

The [3,510 endpoints](depth-counts.csv) use the January 2014 population from the original history. The two water layers are exchanged for the 35% calculation. A [separate check](../../../../scripts/run_v1_depth_weights.R) sets both layers to the blended value and reconstructs the inputs. All 54 checks matched within $10^{-9}$ per thousand. The exercise tests only two layers and three blends. It cannot rule out use of shallower habitats.

## What could discriminate between explanations?

A [new check of the field collections](../eggs.md) finds that only three of seven eggs initially classified as live were collected in the wild. Two came from water shallower than 4 m and contained intact yolks without subsequent evidence of an embryo. The historical egg model assigns every non-deep capsule the mid-layer series. Its two-layer approximation deserves direct testing.

The first habitat question is whether the oxygen profiles retained after pairing represent locations used by young animals and by eggs. Useful evidence would be effort and detections by life stage, season, broad zone and depth, including unsuccessful searches, with dates sufficient to match profiles. Keep juvenile and capsule observations separate. In Swan Basin and the WHA, compare the water at occupied depths with the single deep station and with the full station pool. An independent [survey question](../../v1-survey-design.md) concerns the distribution of net effort, including zero catches. Neither analysis requires publishing individual locations.

The measurements above can identify assumptions worth testing. They do not identify an intervention, assign probabilities to hypotheses, estimate value of information or convert tonnes of injected oxygen into habitat benefits.

## Files and checks

- Join on `component` and `state` to the [central-calendar histories](../../ckmr-freeze/state-probabilities.csv), using `mapping=all`. `replacement=0` denotes higher productivity. No survey or telemetry weights were used.
- [Fields](fields.csv) describes the columns of [substitutions](substitution.csv) and perturbations on the [original](original.csv), [fixed](fixed.csv) and [narrow](narrow.csv) panels. All entries in those four matrices are endpoints per 1,000 starters. The six digits after `b` mark which inputs come from the fixed panel, in Table Head, Swan Basin, WHA order at mid-depth followed by the same order at depth. `F00`, `F63` and `narrow` are the three unperturbed fields. `n_mid` and `n_deep` in the sampling table count station-days for `pooled` and stations otherwise.
- [Layer effects](layers-log.csv) include each cell changed alone, its order average, minimum and maximum. The [aggregation path](sampling-log.csv) gives successive changes and the effects of each Table Head station relative to the fixed panel. Both also have count versions. [Leading cells](leading.csv) records both signs at the symmetric leader and separately names each direction's leader. [Ranges](ranges.csv) summarises by mechanism, productivity, panel and magnitude.
- The [driver](../../../../scripts/run_v1_exposure.R) verified unchanged starting ledgers and serial repeats against parallel results. The [checks](../../../../scripts/check_v1_exposure.R) reproduce prior endpoints, reconstruct the perturbations, compare subset weights with explicit permutations, verify the maxima from paired endpoint ratios and rerun 13 cases from monthly population states. Their largest absolute discrepancy was below $4\times10^{-13}$ per thousand. [Reproduction instructions](../../v1-reproduction.md).
