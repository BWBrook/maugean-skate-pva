# Do differences in oxygen sampling propagate to the population?

*15 December 2026 · Phase 3C.3 · test specified after inspecting the profile and dose contrasts, before propagating them through the population*

The [matched profiles](matched-profiles.csv) suggest a specific question. Restricting both depth strata to the same six deep-capable stations reduces the WHA hatch calculation by an average of 5.07 percentage points in the reference case. What difference can that make to the quantities carried into a population projection?

Use the first 10 complete calendar years common to the six-station broad layers, the 10 m and 20 m bands and the pre-injection monthly panel, January 2014 to December 2023. The 25 m series misses July 2019. Exclude that series from this test. Do not interpolate. Use all 360 central-calendar biological rows in the [archived state table](../ckmr-freeze/state-probabilities.csv) under one mapping. Other observation calendars and absolute mappings duplicate the underlying proportions and unscaled population dynamics. Include both productivity settings and all three event windows. No weights, survey scores, refits, adult reference observations or new interventions enter the calculation.

## Paired forcing substitutions

Keep all histories identical up to 1 January 2014. Substitute only the two dissolved oxygen layers used by the biological processes over the next 120 months. Set no additional random events. Retain the original dated mortality, lag, movement and demographic parameters. Each comparison is within one row of biological assumptions.

1. Compare the original forcing with the six fixed stations at the original broad depths. Repeat with the 10 m and 20 m bands at those stations.
2. To separate the spatial pattern from the mean, take the original broad field $A$ and the matched broad field $B$. Within each month and layer let $s=\sum_z \pi_z (B_z-A_z)$ using the model's fixed 0.55, 0.25, 0.20 reference shares. Test $A+s$ and $B-s$ alongside $A$ and $B$. These are bookkeeping weights. Neither true habitat volumes nor historical occupancy are known. Confirm all four fields remain between 0 and 100% without clipping. For log ratios, report the symmetric decomposition averaging the two orders of changing mean and spatial contrasts. Check addition against the total.
3. Separately substitute the nearest field obeying the shared linear spatial contrast used by O1–O4, holding the three-zone arithmetic mean of each layer fixed. This diagnostic isolates the ratio constraint alone. It makes no attempt to emulate a full harbour model.

## Outcomes and checks

The primary comparison is the percentage change in mature animals at **1 January 2024** from substituting the six-station broad layers. Also show mature females, total free swimmers, incubating eggs, total hatches during the decade, free swimmers in the WHA and the percentage point change in their share of all free swimmers. Report ranges by mechanism and productivity without treating the number of grid points as a probability. Results are scale-free. They cannot revise the [Stage B predictions](../ckmr-preregistration-lock.md), indicate a better fit or establish true habitat exposure.

Require identical initial states and observations prior to substitution. H0, HA and HQ have no exposure-dependent population process and must be invariant. In HM movement alone can change the share in each zone, while aggregate totals must be conserved relative to the original history. Check the final inventories against the monthly ledger. Verify that duplicate survey calendars produce the same projected proportions. Recompute a subset serially and check that the decomposition agrees in both orders when either difference is zero.
