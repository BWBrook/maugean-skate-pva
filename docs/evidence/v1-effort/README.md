# Could differences in net duration erase the rise since 2022?

*15 December 2026 · exploratory analysis of published margins · [design and threshold derivation](../v1-effort-design.md) recorded before the full calculations · [independent review](../phase3c-review.md#independent-check-of-the-duration-bounds)*

**The 2022 duration record could settle one part of the rebound question.** If no included net in 2022 soaked longer than five hours, the observed catch per unit of effective effort rose in each of 2023, 2024 and 2025 under every common duration response considered here. Alternatively, knowing that **at least 234 of the 420 included 2022 nets soaked for an hour or more** would suffice, even without an upper limit. Neither fact has been established from the available tables.

This calculation keeps the catches fixed. It asks how far changing the duration adjustment alone can move the ratios. Sampling variation, season, location, net retrieval decisions and catchability could all contribute to the observed increase. Even a well-established catch-rate rise would leave its demographic interpretation open.

![Lower limits on the rise in effective catch rate with varying maximum soak in 2022. The lower limit reaches parity first for 2023, at a maximum duration of 5.16 hours.](../../figures/v1-duration.png)

## What the published records establish

[Woolley, Moreno & Semmens (2026), Table 1](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf#page=18) give the number of deployments, mean duration and catches in the analysis. We use their values, including **2.7 hours in 2014**. We assume that each mean covers all the filtered deployments in that row and allow 0.05 hours in either direction for rounding. A mean over trips with unequal numbers of nets could give a different result.

| Year | Sets in Appendix 1 | Sets in Table 1 | Filtered catches | Mean hours | Difference in sets | Long sets and metadata exclusions on p. 10 | Remaining difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2014 | 342 | 328 | 158 | 2.7 | 14 | 13 + 1 | 0 |
| 2021 | 395 | 380 | 45 | 1.9 | 15 | 0 + 1 | 14 |
| 2022 | 455 | 420 | 24 | 1.6 | 35 | 0 + 4 | 31 |
| 2023 | 303 | 300 | 57 | 1.8 | 3 | 0 + 2 | 1 |
| 2024 | 316 | 315 | 101 | 1.5 | 1 | 0 + 0 | 1 |
| 2025 | 424 | 424 | 105 | 1.6 | 0 | 0 + 0 | 0 |

[Appendix 1](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf#page=28) covers a wider sampling frame than Table 1. Subtracting the exclusions specified on [p. 10](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf#page=10) leaves a net difference of 47 deployments, 31 in 2022. The [margins](margins.csv) cannot allocate these to filters. Overlap among reasons and the treatment of additional areas need checking. In 2025 the two tables report the same number of deployments even though their area labels differ. Preserve the actual inclusion flags.

The statement on [p. 7](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf#page=7) that soaks were below two hours cannot describe all the included 2014 sets if the reported mean is correct. If no included set exceeded 5.5 hours, at least 61 of 328 must have exceeded two hours. Even 60 sets of 5.5 hours with all the others at two would average only 2.640 hours. The required minimum rises to 66 if the true mean is exactly 2.7. The [earlier interim analysis](https://www.utas.edu.au/__data/assets/pdf_file/0007/1655611/Maugean-skate-2021-interim-report-FINAL.pdf#page=7) describes longer early sets and a different filter. We treat all duration limits as assumptions.

## Comparing catch per unit of opportunity

Let $h$ be the time a net fishes. A common response $f(h)$ gives exposure to capture. We assume it starts at zero, is positive for positive durations and never declines. Each additional minute can add the same or less exposure than the preceding minute. This concave class covers proportional time, the square root of time, rapid saturation and a constant per deployment for any positive time. It excludes a delay before fishing begins followed by increasing returns, and a decline in effective catches at long durations.

For fixed observed catches $C$ compare the rate $C/\sum_i f(h_i)$ in the later and earlier years. The scale of $f$ cancels. Each bound allows the most extreme durations consistent with the means and the stated maximum. Each year pair and each end of its interval can use a different curve or allocation. These are deterministic limits on this standardisation. They contain no probability model for the catches.

| Later year relative to 2022 | Per set | Per nominal hour | Range if both years ≤2 h | Range if both years ≤5.5 h | 2022 limit where lower bound reaches 1 |
|---|---:|---:|---:|---:|---:|
| 2023 | 3.325 | 2.956 | 2.577–3.798 | 0.942–10.391 | 5.162 h |
| 2024 | 5.611 | 5.985 | 4.351–7.737 | 1.590–21.256 | 8.779 h |
| 2025 | 4.334 | 4.334 | 3.360–5.590 | 1.228–15.313 | 6.766 h |

Only the **2022** upper limit is needed for the lower bounds. The later year's maximum possible exposure occurs at uniform durations equal to its largest allowed mean. Without any limit on 2022, the means alone allow the effort to concentrate into one very long set and many very short ones. The lower bounds then fall below one for all three comparisons.

A short proof shows the scale of the result. If 2022 durations are at most two hours, concavity gives $f(h)\ge h f(2)/2$. Mean opportunity per net in 2022 must therefore be at least $1.55 f(2)/2$. In 2023 the mean opportunity is at most $f(1.85)\le f(2)$ by concavity and monotonicity, irrespective of the longest set. The catch ratio of 3.325 per deployment thus gives a lower bound of $3.325\times1.55/2=2.576875$. The finite calculation tightens this slightly. Under that same two-hour assumption the 2022 mean would have to be at most $2/3.325=0.602$ hours for duration alone to permit parity with 2023, keeping the later mean below two.

**The comparison with 2014 is different.** For 2024 versus 2014 the two nominal rates already straddle equality (0.666 per set and 1.198 per hour). For 2025 versus 2014 the largest ratio with a two-hour limit in 2025 is 0.912. A 5.5-hour limit instead permits 1.817. The [full grid](bounds.csv) covers all 15 year pairs.

**The comparison between 2024 and 2025 is especially sensitive.** With 2025 capped at two hours, the largest 2025 to 2024 ratio is 0.996. The bound reaches parity if the permitted maximum across all sets is increased to about 2.0075 hours. A single exception would need to reach 4.46 hours if all other 2025 sets remained at or below two. Neither calculation estimates the actual distribution.

## What the extremes require

For a lower bound take the smallest earlier total time $T$ and the largest later mean $a$. Write $R$ for the later to earlier ratio per set, $n$ for the earlier number of deployments and $U$ for the earlier maximum. With $k=\lfloor T/U\rfloor$ and $r=T-kU$, the sharp lower limit is

$$\frac{R}{n}\left[k\min(U/a,1)+\min(r/a,1)\right].$$

The common curve $f(h)=\min(h/a,1)$ gives the smallest possible value of $f(h)/f(a)$ at every earlier duration. Concentrating hours into $k$ deployments at $U$, with one remainder if needed, minimises the total for that curve. The other nets approach zero duration. The later durations are uniform at $a$. Interchange years and invert to obtain the upper bound. Zero duration is a limit, and a reported mean may exclude a rounding boundary. A bound reaching one does not guarantee a feasible exact equality. The [threshold derivation](../v1-effort-design.md#correction-to-the-direction-of-the-threshold) gives the inverse calculation for the year with lower catch per deployment.

Two **post-hoc** checks show how sensitive the lower limit for 2023 is to very short deployments.

- An illustrative reversal uses 118 sets of 5.49 hours and 302 sets of one minute in 2022. Give all 300 later sets 1.84 hours and use a common curve saturating at 1.84 hours. Both means round as reported. The adjusted ratio is 0.956. This demonstrates mathematical feasibility. There is no evidence the field programme operated this way.
- With a five-minute minimum and a 5.5-hour maximum in 2022, the lower bound rises to 1.012. At a 30-minute minimum it is 1.411. The [minimum-duration grid](minimum.csv) first gives each earlier net the minimum and concentrates only the remaining hours. A 30-minute minimum without any upper limit still permits a ratio as low as 0.904.

## A check the data holder could run

This is a further exploratory shortcut. Only duration summaries for the 420 filtered 2022 deployments are needed to establish a sufficient condition. For later year $y$, cap every 2022 duration at the *later* maximum mean $a_y$ and sum the capped hours. A rise is assured under this response class if

$$\sum_i \min(h_{2022,i},a_y) > \frac{24\,n_y a_y}{C_y}.$$

This follows from the same pointwise inequality and uses no 2022 mean or maximum. The [derived checks](summary_request.csv) use the published later counts and allow for rounding of their means.

| Later survey | Cap applied to 2022 soaks | Required capped total, h (strictly above, rounded) | Sufficient number lasting ≥1 h |
|---|---:|---:|---:|
| 2023 | 111 min | 233.6842 | 234 |
| 2024 | 93 min | 116.0198 | 117 |
| 2025 | 99 min | 159.9086 | 160 |

Each net soaking at least an hour contributes at least one capped hour in every column. This gives the single sufficient count of 234. Smaller counts can also suffice. Use the formula at a boundary. Ambiguous, missing or rounded individual times require a check of their measurement precision.

The [effort functions](../../../R/v1_effort.R) can run locally on an anonymous table. `v1_effort_margins(sets)` needs just year, inclusion and duration. It separates all, included and excluded sets and counts unusable times. Repeat for the successive inclusion filters and verify complete coverage of the filtered sample before use. The [design guide](../v1-survey-design.md) covers common support by trip, location, season and gear. No contact has been made with data holders.

With all the durations, `v1_duration_known(first, second, catch_first, catch_second)` in the [duration code](../../../R/v1_duration.R) gives sharp bounds for a fixed pair of positive duration vectors. Evaluate the ratio for a cap at every distinct observed time. A piecewise linear interpolation of any admissible response through the origin and these times has nonnegative, nonincreasing slopes. Consequently its values are sums of capped linear responses with nonnegative coefficients given by the drops in slope, including the last drop to zero beyond the largest observed time. The ratio of two such sums is bounded by the smallest and largest individual ratios. This does not require disclosing the vectors.

## Limits and checks

The [original forecast](../v1-conditional-protocol.md) used powers of the annual mean. The [contrasts](contrasts.csv) retain those plug-in calculations, including `sqrt_of_mean`. The bound for `sqrt` in [bounds.csv](bounds.csv) instead sums the square roots of individual times. `split` uses 5.5 hours in 2014 and two hours later. `wide` uses 5.5 hours throughout. `mean_only` imposes no separate upper limit. For `equal_possible` in the contrast table no spread is needed and no threshold is reported.

The [checks](../../../scripts/check_v1_duration.R) reconstruct all 180 pairs of limits directly from duration vectors, compare all 15 comparisons to a numerical search and verify the earlier per-set and per-hour calculations. Enumeration of 125 allocations and 34 nondecreasing concave curves gave a maximum discrepancy of $1.11\times10^{-16}$ in the normalised opportunity. Another 4,096 positive-duration pairs test the calculation for known times. [Reproduction guide](../v1-reproduction.md#net-duration-and-effort).

A common duration response is a separability assumption. Early retrieval in response to catches, different habitats, time of day and changing gear efficacy can violate it. These bounds do not standardise those factors, propagate observation error or account for the dependence of nets within trips. They cannot establish abundance recovery or identify which mechanism drove the catches. The earlier [survey forecasts](../v1-hindcast-report.md) and external predictions remain frozen.
