# Which exposure months can influence the mature census?

*15 December 2026 · exploratory response to [independent review](../../phase3c-review.md#independent-check-of-the-exposure-results), specified after the original results and before these calculations*

The [first comparison](README.md) applies the same perturbation in 60 months. Its outcome is the mature population on 1 January 2024. A change in late 2023 could affect hatchlings but have no effect on that census. Also, the juvenile survival curve does not vary by season. A larger warm-season response could follow the timing of low oxygen, the age structure, the end date or some combination. This is a check of what the historical model measures. No survey observations, new probabilities, fitted responses, release or intervention scenarios enter.

## Paired projections

Use the same January 2014 state for each biological history as in the [previous experiment](../exposure-design.md), retaining the location, age and exposure of eggs already present. Preserve all movements, demographic schedules, the historical fishing calendar and the dated event. Keep all three profile panels. The outcome remains mature animals per thousand initial free swimmers.

1. **Juvenile response, HJ.** Use all 270 settings from the [depth control](depth-design.md). Vary both layers by ±2 saturation points in one zone and season at a time. Repeat the same six contrasts with the monthly oxygen field replaced by its annual arithmetic mean within year, layer and zone. Repeat again after exchanging the first and second six months within each calendar year. The latter exchanges warm and cool months while preserving the actual oxygen values in the year. Leave the biological calendar untouched. These are timing controls, not physical histories. Compare the strongest symmetric response in each season under all three calendars. Also show where the measured blends sit relative to the midpoint.
2. **Egg response, HE and HX.** Keep every one of the 22 HE and 216 HX histories and observed oxygen timing. Assign 0.15, 0.50 or 0.85 of eggs newly laid from January 2014 to deep water. These are the [input range and reference value](../../../../data/parameter-evidence.csv). A capsule stays in its assigned layer. Keep the initial egg inventory in its original layers under all three allocations. For each of the 2,142 settings vary each of the 12 combinations of zone, layer and season by ±2 points separately. Compare the leading combination across deep shares and sampling panels. Report the absolute responses as well as any switch. No new assumptions on shallow habitat, embryo tolerance or adult mortality are justified by the [field collections](../eggs.md).

Use the same symmetric response as before, $g=5\log(M_+/M_-)$ in annual log points. Compare all **30,564 pairs** of endpoints. Preserve ties and identify zeros at numerical tolerance $10^{-10}$. Treat all counts of settings as descriptions of a finite grid. The three histories with measured, flat and exchanged timing have different baseline oxygen fields. Each comparison of signs uses the same underlying field.

## Annual contributions

Starting with all negative perturbations, change one calendar year at a time to the corresponding positive shift. Do this in both chronological and reverse order. For year $t$ use $5\log(M_{\rm after}/M_{\rm before})$ under each order, with all other years held at their current signs. Sum across years to recover $g$. Report both orders and their average. These two paths are a diagnostic of interactions across years. They do not average all possible orders.

The historical expectation model is linear in animals and eggs. At each year boundary save the forward population vector and the backward value of each component for the terminal mature census. Their inner product gives the endpoint for a path that uses the first trajectory up to the boundary and the other thereafter. Check mixed paths against direct forward runs. Use the first age at maturity of each sex and the hatch date to establish the last month when an egg exposure can affect this endpoint. Juvenile survival acts until 48 months in HJ, which includes some mature males. Test the late-month limits explicitly.

For the leading response in each season report contributions by year, the fraction from 2014–18 and the largest yearly contribution. Compare the order dependence with the difference between seasons. The leading cell is selected over the whole decade. Its annual contributions need not be the largest ones in each year. No independence is assumed among months or calendar years.

## Verification and interpretation

Require positive endpoints, identical starting populations within history, monotone responses, balance of the forward and backward calculations and telescoping sums. Match the two signs for every previously observed HJ setting, and every original two-point egg case at a deep share of 0.50. Test initial capsules and changes to new laying independently. Repeat selected cases in serial. Include reproducible checks for the public summaries and exclude bulk trajectories.

The tests condition on the assumed functional forms for the survival modifiers, including their floors and slopes, and on the original census date. The additional egg fractions are assumptions. They cannot identify habitat use, turn recovery counts into deposition rates, establish a seasonal physiological effect or optimise survey effort.
