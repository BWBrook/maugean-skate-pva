# Which oxygen exposures can affect the mature census?

*15 December 2026 · exploratory historical comparison · [design](../timing-design.md) recorded in [e997121](https://github.com/BWBrook/maugean-skate-pva/commit/e9971211ed6a309508ace4924243962670704cfa) after the [exposure review](../../../phase3c-review.md#independent-check-of-the-exposure-results)*

**The larger juvenile response in November–April follows the timing of the oxygen observations.** When we exchange the first and second halves of each year's oxygen record, the largest response switches to May–October in all 270 comparisons. A smaller November–April advantage remains if we remove seasonality in oxygen altogether. The model uses the same physiological response curve every month.

**Egg exposure has a much earlier window of influence.** New hatchlings need at least three years to contribute to the mature population in this model. None of the changes to egg survival in 2021–23 can affect the 1 January 2024 mature census. The season giving the strongest response also depends on where we assume eggs are laid.

![The oxygen timing controls reverse the largest seasonal juvenile response. A comparison of annual contributions at Table Head shows why the last three years have no effect through egg survival.](../../../../figures/v1-timing.png)

## What we compared

For each history we start from the same population and incubating eggs on 1 January 2014. We shift oxygen saturation by two percentage points up or down in a given zone and season during 2014–23. Each season comprises 60 months. As in the [earlier work](../README.md#changing-oxygen-by-the-same-amount), the outcome $M$ is the expected number of mature skates per thousand initial free swimmers. We use both shifts to measure the response

$$g=5\log(M_+/M_-).$$

This is half the difference in annualised growth on a log scale multiplied by 100. One **annual log point** amounts to a factor of $\exp(0.01)$ in annual growth. All comparisons use the largest $g$ available in each season, allowing the zone or layer to differ. There were no ties. The tables give ranges across model settings. They do not estimate sampling error or assign probabilities to the settings.

- In the juvenile model **HJ**, shift both layers in a single zone together. The biological input is a weighted mean of oxygen at 5–15 m and below 15 m. The weight on the 5–15 m series is 0.35, 0.50 or 0.65. All six zone and season combinations are tested.
- In the egg model **HE** and the egg plus adult event model **HX**, shift one layer at a time. Each capsule experiences seven months in its assigned layer. Test all 12 combinations of zone, layer and season. The different exposures in HJ and HE/HX preclude a direct comparison of intervention benefits.
- Use the [original profiles and two matched panels](../../README.md). The six stations in each matched panel comprise four in Table Head, one in Swan Basin and one in the World Heritage Area (WHA). The broad layers are the same as the original. The narrow bands sample 10 and 20 m, each ±1 m. The analysis keeps each history's starting biology, historical fishing and any adult event fixed. There is no refit.

## Holding the biological calendar fixed

The 270 comparisons cross 30 juvenile histories with the three sampling panels and three weights. For the annual-mean control we replace the 12 monthly values in each year, layer and zone by their arithmetic mean. For the exchange we swap January with July, February with August and so on, within each year. Each season then receives the other season's oxygen values. Both controls preserve every annual mean. The paired shifts are applied after changing the calendar.

| Juvenile oxygen record | Number with a larger warm response | Median warm minus cool, annual log points | Range | Median gap divided by the larger response |
|---|---:|---:|---:|---:|
| Measured months | 270 / 270 | +0.15937 | +0.00504 to +0.44789 | +43.5% |
| Constant within year | 270 / 270 | +0.00770 | +0.00004 to +0.05584 | +3.7% |
| Half-years exchanged | 0 / 270 | −0.11949 | −0.38768 to −0.00204 | −39.1% |

The warm advantage shrinks in every case under constant oxygen within years. Any remaining difference can arise from the biological schedule, the distribution of ages, cohort history and the date of the endpoint. Flattening also changes the range of exposures on a nonlinear curve. Subtracting the control from the original cannot isolate a causal share of the response.

For example, with the original profiles, higher productivity, a 25% juvenile midpoint and 65% mid-layer weight, the warm and cool responses are 0.07854 and 0.03707 points. They become 0.02092 and 0.02010 when oxygen is constant within years, and 0.04328 and 0.08009 with the seasons exchanged.

The [monthly blends](blends.csv) help explain the size of the effect. In the WHA the original series has warm and cool medians of 48.66% and 59.92% at this weight. The six-station broad panel gives 37.13% and 48.28%. The number of warm months below the 25% midpoint increases from one to five of 60. There is one such cool month in each panel. Midpoints, slopes, floors and depth weights are assumptions. The [within-zone comparisons](../README.md#does-the-seasonal-pattern-survive-a-change-in-depth-weights) also show that a larger warm maximum can coexist with a larger cool response in a particular zone.

## Changing where eggs are laid

We varied the share laid below 15 m for eggs deposited from January 2014 onwards. Eggs already present retain their layers. The first hatches affected by a change in allocation are in August 2014. The remaining eggs are assigned the 5–15 m series. The [field evidence](../../eggs.md) allows a shallower habitat too. These three allocations span the input range. They are not estimates of deposition.

| Deep share | HE, cool maximum | HE, median maximum in annual log points | HX, cool maximum | HX, median maximum in annual log points |
|---|---:|---:|---:|---:|
| 0.15 | 2 / 66 | 0.0260 | 112 / 648 | 0.0270 |
| 0.50 | 47 / 66 | 0.0781 | 416 / 648 | 0.0817 |
| 0.85 | 54 / 66 | 0.1603 | 476 / 648 | 0.1697 |

With history and panel held fixed, changing the deep share switches the leading season in 52 of 66 HE cases and 364 of 648 HX cases. The leading layer changes in 34 and 324 respectively. At least one of zone, season or layer changes in 56 and 460. Some HX cases share the HE dynamics at zero excess mortality.

For HE with higher productivity, the 32.5% midpoint and the six broad profiles, a 0.15 deep share gives the largest response at 5–15 m in the WHA in the warm season (0.02478). At 0.50 and 0.85 it occurs below 15 m in Table Head in the cool season (0.09012 and 0.20217). The model cannot resolve this choice from recovered empty cases.

## Which years contributed?

Start with all years shifted down and successively switch each year to the positive shift. Assign $5\log(M_{\rm after}/M_{\rm before})$ to that year. Repeat in reverse order. Both paths sum to $g$. We average the two contributions for each year. These are two ways of allocating interactions across years. The cell in each season is chosen over the whole decade and kept fixed through each path.

| Measured calendar | Median share from 2014–18, warm (range) | Median share from 2014–18, cool (range) | Range of the largest single year's share across both seasons |
|---|---:|---:|---:|
| HJ | 62.3% (50.1–73.8%) | 53.5% (5.8–68.4%) | 14.3–90.2% |
| HE | 89.7% (83.7–93.1%) | 87.4% (84.1–92.7%) | 19.1–57.0% |
| HX | 90.4% (84.4–94.2%) | 89.8% (84.1–96.4%) | 19.1–72.8% |

The first model age with positive maturity is 48 months for females and 36 months for males. The last egg exposures that can affect the terminal count are December 2019 for females and December 2020 for males. The male fraction mature at age three is small. In HJ the survival modifier acts at ages below 48 months, including some mature males. Even a December 2023 change can affect both sexes in the January census.

Across the measured records, reversing the allocation order changes the early share by at most 2.90 percentage points for HJ and 0.46 for HE/HX. The largest absolute change in a single year's attributed response exceeds the gap between the two seasonal maxima in 69 of 2,142 egg settings, zero of 270 HJ settings, and three of the 270 HJ settings with exchanged timing. The decade totals do not depend on the order. Precise attribution to an individual year deserves more caution.

The early share for eggs follows in large part from the lag and census date. The actual surveys include immature animals and continue through 2025. This modelled mature endpoint cannot show whether recent recruitment contributed to those catches.

The results favour examining **cohorts at the relevant ages**. Recent oxygen conditions can be assessed against egg and juvenile outcomes before they could register in a mature census. To learn which exposure series applies, we need observations of stage, season, depth and search effort, including unsuccessful searches. These calculations cannot allocate survey effort or rank management options.

## Data and verification

- [Comparison](comparison.csv) contains the two maxima for each of 2,952 settings, their difference and the annual summaries. `weight` is the mid-layer coefficient for HJ and deep deposition share for eggs. `replacement=0` indicates higher productivity. `component` and `state` identify the [central histories](../../../ckmr-freeze/state-probabilities.csv). TH, SB and WHA denote Table Head, Swan Basin and the World Heritage Area.
- The signed endpoint matrices cover [HJ](endpoints-hj.csv) and the [original](endpoints-original.csv), [fixed broad](endpoints-fixed.csv) and [narrow](endpoints-narrow.csv) egg panels. The columns starting with `minus_` and `plus_` give $M_-$ and $M_+$ for a common zone, season and where applicable layer.
- Both orders for every seasonal maximum are available for [juveniles](years-hj.csv) and for eggs on the [original](years-original.csv), [fixed broad](years-fixed.csv) and [narrow](years-narrow.csv) panels. `f2014` to `f2023` and `r2014` to `r2023` give annual increments in the units of $g$, indexed by exposure year. The [blend table](blends.csv) reports percentiles, counts below the midpoint and mean half-differences in monthly log survival without demographic weights.
- The [projection](../../../../../R/v1_timing.R) pairs forward population counts with backward contributions to the final census. The maximum absolute discrepancy across annual boundaries was $1.14\times10^{-13}$ per thousand. Across 20,376 endpoints from previous runs the maximum difference was $5.68\times10^{-13}$. Runs with 24 and 16 workers produced identical CSV output for all **30,564 pairs**.
- The [independent calculation](../../../../../scripts/check_v1_timing.R) multiplies monthly exposures for dated cohorts at hatch. Across 70 projections in seven settings, its largest discrepancy was $1.99\times10^{-13}$. Another 56 direct projections checked mixed sequences of positive and negative years. Checks also cover the initial eggs, final month of influence, and both sums for each of 5,904 maxima. See the [reproduction guide](../../../v1-reproduction.md).
