# Two additional controls before review

*17 December 2026 · Exploratory checks proposed after the [planned tests](design.md) and [follow-up](followup.md)*

The regulated equilibrium contained different numbers of mature animals under the two competition assumptions. The historical example of converting gear-vulnerable animals to total abundance used a growing age distribution. These observations motivate the first check. The monthly-mean oxygen cycle also required fewer potential hatchlings than the repeated measurements. Several effects are bundled in that comparison, motivating the second check.

## Size and depletion

Use the operational 13-year life schedule with reference maturity. For each feedback curve and placement, take its own benign equilibrium proportions in every age, sex and egg cohort. Start at 0.5, 1 and 2 times capacity for each of the three design capacities. Verify the trajectories on the relative scale. For an unregulated control use the same starting proportions with all feedback suppressed throughout. At a given starting fraction each comparison should be invariant to absolute scale.

Apply the lower, central and upper abundance anchors alternatively to all free swimmers and to those above a length cut. Use the cut and both bounds from the parameter table. Calculate the fraction above the cut in each equilibrium before converting the anchor. Cross these sizes with the three capacities. Retain both initial and final counts and fractions after 27 years of benign conditions. Include a check against the two [historical translations](../density-scale.csv) at the central cut. Use these numbers as hypothetical initial conditions only. No feedback is retrofitted to the historical model.

## Order of exposure

Repeat the operational 2012–23 joint egg and juvenile response at low density. Compare the original ordering with four controls.

1. Replace each calendar month's oxygen observations by their arithmetic mean at each zone and depth.
2. Average the **monthly survival multipliers** instead, separately for each zone and stage or egg depth, then repeat those twelve months.
3. Permute complete calendar years without replacement.
4. Permute years without replacement separately for each calendar month. Preserve all zones and depths together in every draw. The two permutations preserve every observation and every calendar-month marginal.

Use 64 independent pairs of permutations with the same January permutation within each pair. Measure the required number of potential hatchlings per active female. Report spread across permutations and Monte Carlo error of the paired mean separately. These rearrangements are mathematical controls, without an assumption of exchangeability for inference. They differ from the withheld-year exercise, in which the independent-month model samples with replacement from training years. No test of future event probability is intended.

## Implementation check

In addition to the density-independent restart, replay one year with both biological responses in small regulated individual populations. Recompute the density term outside the new process from the realised population each month. Check the annual rate adjustment, random number stream and resulting state against the original individual steps. This software check was added and run during development. It does not estimate demographic risk.
