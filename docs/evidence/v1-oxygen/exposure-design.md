# Which oxygen measurements matter to the historical model?

*15 December 2026 · follow-up to independent review of the [population experiment](population.md). Design set before the new runs.*

This is a deterministic sensitivity analysis over the observed decade. It tests how the assigned exposure affects the model. No perturbation corresponds to a specified operation in the harbour. We have no occupancy weights or sampling error distribution that would let us attach probabilities or calculate the value of a monitoring programme.

## Target and controls

Use the 360 central-calendar biological rows from the [archived state grid](../ckmr-freeze/README.md), without weighting. Keep the original survey data and probabilities out of any fit. Hold the population fixed within each row on 1 January 2014. Compare the expected number of mature animals on 1 January 2024 after the same dated fishing and event hazards. Use the three complete [exposure panels](README.md) of 120 months each. The fourth panel at 25 m has a gap.

Define the primary change in annual log growth as $10\log(M'/M)$, where $M$ and $M'$ are the original and modified mature endpoints. This is $100 \times$ the difference in annualised log growth over ten years. We call the units annual log points. Report the endpoint difference per 1,000 initial free swimmers alongside changes in log growth. Large proportional changes may accompany very few animals. Do not count rows as independent data, extrapolate outside the grid or infer a long-run stochastic growth rate.

For each comparison, require exact agreement of starting censuses and a positive denominator. Reproduce the original, fixed and narrow endpoints independently from the [paired population table](population.csv). Require zero mature response in H0, HA, HQ and HM. H0, HA and HQ have no exposure-dependent population process. HM allows movement but identical local survival and fecundity. Check the sign under HE, HJ and HX against monotonicity. Directly repeat selected cases in serial and check all effect calculations from compact results.

## 1. Separate sampling choices

The earlier broad-layer substitution changed station membership, pairing, the weighting of station days and the depths represented. Use the original 14-station pool in two intermediate calculations.

- Within each available station and layer take the median across daily medians before taking the zone median. Stations sampled in only one layer contribute to that layer. Compare this with the original pooled station-day calculation.
- Retain only station-days with both layers before aggregating within station and zone. This rule necessarily drops stations that never reach the deep layer. Report actual station support. Finally retain the six deep-capable stations throughout. Compare these steps on the log scale in the stated order. They describe a path through different estimates of exposure. They do not identify causal effects of station location.

In the four-station Table Head zone, replace its six-panel median by each eligible station alone using the same broad layers across the decade. Keep Swan Basin and WHA fixed. Compare the within-zone spread in measured exposure and model responses with the change from the original to the fixed WHA inputs. The spread within Table Head illustrates the consequences of using one station. It cannot estimate representativeness or uncertainty for a different zone.

## 2. Separate layers

Compute all 64 combinations of old and new broad-layer inputs across the three zones and two depths. Include the one-layer and one-zone changes in isolation. Attribute the total change to the six cells by averaging the incremental difference over all orders of substitution. Equivalently, for a particular subset of $k$ preceding cells its weight is $1/[6 \binom{5}{k}]$. Check that contributions add to the original difference. Report single-layer and paired-layer effects for the WHA and the degree of order dependence. Use both annual log growth and mature numbers. This comparison is exploratory, motivated by the strong WHA signal and the single persistent deep station there.

## 3. Test the background and the scale of a perturbation

Within each of the three monthly panels vary one zone × depth × season at a time. Use the November–April and May–October definitions. Each of the 12 tests affects 60 observed months spread over the decade. Also vary all 12 cells together. Compare both signs at 2 and 5 saturation points. At 5 points limit the magnitude symmetrically to the smallest available margin across the three panels at each zone, depth and month. The only restricted values are 4.40 in the Swan Basin mid-layer in January 2016 and 3.00 and 4.05 in the WHA deep layer in June 2014 and October 2022. All 720 cells support two points. A common change is a stress test even where the observed panels agree.

- For changes $g_+$ and $g_-$, report both signed values and the symmetric response $(g_+-g_-)/2$. Compare the leading cell by absolute symmetric response within each biological row across panels and magnitudes. Preserve ties and zero responses. Inspect the leading cells across the midpoint grid within each mechanism.
- Report directional asymmetry $|g_++g_-|/(g_+-g_-)$ for nonzero monotone responses, including the leading cell. For each sign report the departure of the simultaneous perturbation from the sum of the 12 single-cell changes. Divide its absolute value by the larger absolute change in that comparison. Show absolute discrepancies as well. Do not infer a linear general response from a near-zero effect or a strongly asymmetric contrast.
- Compare the largest single-cell five-point response with the changes caused by the two substitutions from the original panel. Use this to identify where assignment of the exposure itself is consequential. A result that changes across backgrounds, response curves or directions cannot justify one universal priority for monitoring.

## Deliverables and limits

Publish the derived station aggregates, the compact response summaries, the signed changes and code to reconstruct the internal checks. Keep large intermediate arrays outside Git. Verify a subset against the direct monthly projector. Keep all [prior evidence records](../v1-record-sha256.csv) intact. Any new field observations, inference about occupancy, prospective calibration, intervention specification or stochastic risk study would be a separate analysis.
