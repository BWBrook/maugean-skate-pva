# Exploratory checks after the forecast lock

*15 December 2026 · same six surveys · no external comparison*

The [review plan](../v1-review-experiments.md) records the principal comparisons after the original results were known and before the new runs. The common-season contrasts and the within-class size analysis were added after inspecting those runs. Every result here is descriptive or exploratory. The [locked forecasts](../ckmr-freeze/README.md) remain unchanged.

## How much of the decline comes from productivity?

- [Background](background.csv) partitions each endpoint decline probability into contributions from the two original settings. `replacement=1` sets benign hatch survival to 0.27858. `replacement=0` uses 0.55. The likelihood is conditional on the nominal 2014 reference rate, integrated across its prior. Under HA the lower setting always declines, with median annual rate 0.971. The higher setting always increases, with median 1.067. The decline probability for HA therefore equals the mass on the lower setting, 0.829. Across all hypotheses the prior, survey-only and joint probabilities of decline are 0.565, 0.842 and 0.824. The interval for the annual rate spans a region with little support. Only 3.92% of joint mass lies in $(1,1.02]$.
- [Background evidence](background-evidence.csv) integrates hypotheses and nuisance parameters separately at each endpoint. Entries in `counts`, `size_increment` and `tag_increment` are successive changes in log evidence in favour of replacement. Their sum is `joint`. Together the later observations contribute −0.899 log units. With fixed exposure exponents 0, 0.5 and 1 the full-data odds for replacement are 6.01, 3.68 and 2.07 to one. The exponent weights in the [full fit](../v1-hindcast/marginals.csv) average 0.277, 0.344 and 0.379 across hypotheses.
- [Abundance variance](log-abundance-variance.csv) uses independence of the scale and structural state. Variance of log abundance equals the variance of the original log scale plus the weighted variance of the log demographic ratio. The two inclusion assumptions are never averaged.

### Additional fits

[Graded productivity](graded.csv) and the [profile by hatch probability](productivity-profile.csv) integrate 5,239,485 structural rows. Each level has its own stable age distribution. The two-endpoint case reproduces the original integrated evidence, held-block scores and targets. The change in pooled decline probability from nine to seventeen levels was 0.0089, below the 0.03 trigger for a further refinement. The equal-weight runs use log spacing. The `proportional_H` runs tilt those same 17 masses in proportion to the hatch probability, approximating equal spacing on the original scale. This also changes the prior. The profile records prior-to-training and prior-to-full updates at each level.

The [original dispersion grid](../v1-conditional-protocol.md#annual-filtered-catch) puts 0.665 of fitted mass at its smallest count size of 2 and 0.696 at its smallest size-class concentration of 20. The extended grid adds 1 and 10, respectively. The two-endpoint fit gives these new levels 0.214 and 0.364 of fitted mass. A larger variance remains plausible, particularly for sizes. Decline probabilities with the extension are 0.800 at the two endpoints, 0.679 for the 17 equal masses and 0.627 with the proportional tilt. None replaces the original forecast.

## What evidence supports a shared mortality event?

For [event transfer](event-transfer.csv), let $S(e,w)$ denote survey likelihood integrated over all other parameters, $T(e,w)$ tag likelihood, and $E$ averaging over excess mortality $e$ and its window $w$. HA and HX use their own original excess grids. The three comparisons within each family use

| Assumption | Integrated probability of the observations |
|---|---|
| Same excess and window for tags and population | $E[ST]$ |
| Separate, independent draws with the same marginal priors | $E[S] E[T]$ |
| No population excess, possible tag excess | $S(0) E[T]$ |

The ratio $S(0)/E[S]$ is the survey posterior probability at zero divided by its prior probability. The [calculation](../../../scripts/diagnose_v1_results.R) recovers $E[ST]$ from the saved survey masses and a new summation over dated tag outcomes. It matches the original full-data evidence and weights. Ratios below one favour the denominator. Sharing has 0.54–0.88 times the evidence of tag-only excess across the two extreme exit interpretations. A tag-only model does not specify why those deaths occurred.

[Common event](common-event.csv) adds the same 11 excess levels and three windows to all mechanisms, with 5,533,110 structural rows. HA now represents the common event alone. H0 and HM have identical primary likelihoods to that case. HE, HJ, HQ and HX add an egg, juvenile, availability or combined egg and spring effect respectively. The five weights in that order starting with HA are 0.222, 0.209, 0.148, 0.178 and 0.243. Under extended dispersion they range from 0.151 to 0.250. This comparison asks which process adds information *given* a common event option. It cannot establish transfer.

## How much does oxygen conversion change?

[Exposure changes](oxygen-conversion.csv) count months by zone and stratum. Each sign shifts 102 of 1,539 cells from October 2011 to December 2025. Only 68 of 1,026 active mid-depth and deep cells change. They are in Table Head and Swan Basin from August 2024. A traced egg pathway first changes hatches that August, too late for those animals to mature by the last November 2024 census. In the [structural runs](../v1-hindcast/stress/structural.csv) the change in log evidence is less than 0.000003 for HX and +0.073 or −0.084 for HQ. This checks the conversion code and the short exposure window. Earlier profiles can have other errors.

## Common seasons

[Annual and seasonal rates](seasonal-rates.csv) and [all 15 year pairs](seasonal-ratios.csv) use the [published summaries](../../../data/historical-seasonal-cpue.csv). Winter and spring occur in all six years. For common spring weight $a$ consider the ratio

$$R(a)=\frac{(1-a)W_2+aS_2}{(1-a)W_1+aS_1}.$$

For positive rates it is a weighted mean of the two seasonal ratios with weights proportional to $(1-a)W_1$ and $aS_1$. Its range is exactly the interval between them. A blank parity weight means no unique crossing on $[0,1]$. The same argument applies to all shared seasons in a particular pair. Autumn also rose from 0.009 to 0.020 between 2022 and 2023. No calculation here accounts for covariance, season-specific site allocation or gear changes.

## Lengths within the two size classes

The [sex-specific expectations](length-expectations.csv) average the fraction below each cut across all rows using the original full-history weights. The [observed bounds](../v1-audit/length-bounds.csv) allow any position within each 10 mm bin and assign unlocated bars freely. At fixed length for age, 13 recorded females and one male exceed the [maximum model length](upper-length-support.csv) even taking the low ends of their bins. Doubling the ambiguity to ±10 mm leaves four females and one male above those maxima. This concerns the deterministic length assumption. The primary observation model used a single class boundary.

For the [within-class expectations](within-class.csv) we calculate the fraction in each sex below $c$ among skates below 600 mm for $c<600$. For $c>600$ we calculate the fraction from 600 mm up to but excluding $c$ among those at least 600 mm. The [length code](../../../scripts/check_v1_lengths.R) first forms these ratios separately for every structural row, then averages them. Sex or class totals do not reweight the rows. The 5% and 10% CV cases integrate lognormal length at age at fixed arithmetic mean through retention and availability. Halving the integration width from 0.5 to 0.25 mm changed cell probabilities by at most 0.0000026. Spot checks by adaptive quadrature differed by less than 0.0000005.

The [observed within-class bounds](within-class-bounds.csv) use the [digitised bars](../../../data/historical-length-bins.csv), the combined Figure 2 count below 600 mm, and both sex totals. For each fish enumerate possible assignments outside the class, inside below the cut or inside at or above the cut. Retain every attainable pair of class total and count below the cut compatible with the other sex. Compute extrema of the fraction over these pairs with positive denominators. A blank fraction indicates an empty class. The count extrema need not occur at the same assignment. The default half-width is 5 mm, with a 10 mm sensitivity. The lower bin edge is included.

These diagnostics were selected with the observed distributions in view. Bin uncertainty, the range of structural expectations and variation among observed samples are different quantities. The analysis assumes that the displayed size percentages and histogram refer to the same recorded fish. The [Appendix 1 classification](../../../data/historical-appendix1.csv) differs in several years and is kept separate.


## Can the two size samples be reconciled?

[Woolley et al. (2026), p. 17](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf#page=17) give 61 small, 416 larger and 13 unclassified skates among 490 captures on filtered sets. The six Figure 2 samples contain 66 small and 416 larger skates among 482 fish. The report uses both >600 and ≥600 mm in describing the larger class. Here it means the classified complement of <600. This assumption needs a raw-data check for animals exactly 600 mm long.

Suppose the filtered classified fish are a subset of the Figure 2 fish, which in turn belong to the annual raw catches. The five additional classified fish must all be small. At least three occurred in 2014, since 161 were measured and 158 caught on included sets. At most five, one and one extra fish occurred in 2014, 2022 and 2024, respectively. The other three years have no excess catches. This gives exactly [four allocations](allocations.csv) of five, with counts in those three years of (5,0,0), (4,1,0), (4,0,1) or (3,1,1).

The [recalculation](../../../scripts/check_v1_filtered.R) evaluates every original size likelihood for each allocation under the same count and tag likelihoods. Figure 2 reproduces all 1,080 demographic weights. The [four filtered cases](filtered-sensitivity.csv) give 82.42–82.55% for a mature decline versus 82.35% originally, and 29.37–30.68% for an annual rate below 0.95 versus 29.71%. The pooled filtered total spans both parts of the time split, so only the six-survey fit was used. These cases test one possible reconciliation. They do not identify which fish were retained or resolve the separate Appendix 1 discrepancies.

[Technical assessment](../v1-hindcast-report.md) · [Computation](../v1-reproduction.md)
