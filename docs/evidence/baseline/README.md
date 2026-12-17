# When can Maugean skate replace themselves and recover?

*17 December 2026 · Phase 3C.4 · Conditional experiments awaiting independent review*

**The population can replace itself at low density and still lose mature females from a depleted starting point.** In one experiment, the reproduction number at low density was 1.36. We then started with half the animals and eggs of a benign equilibrium. After 27 years of the same repeated oxygen conditions with density feedback, mature females stood at 40.8% of that equilibrium, down from 50%.

That result describes a constructed population. We have yet to establish how strongly oxygen affects each life stage, the population's current depletion or how often particular exposure sequences will recur. The experiments use public observations. They give no probabilities to management outcomes. The [historical analysis](../v1-hindcast-report.md) remains frozen and the external comparison stays sealed.

[Design](design.md) · [Follow-up](followup.md) · [Additional controls](controls.md) · [Calculations and checks](methods.md) · [Reproduce](reproduce.md) · [Review brief](review.md)

## What changes the replacement threshold?

Count **potential hatchlings of both sexes per active female per breeding year**, before additional oxygen losses. The reference assumes 24 eggs and 55% benign survival, giving 13.2. A mature female breeds with probability 0.85. The age limit here is 13 years. These are [model inputs](../../../data/parameter-evidence.csv), with substantial uncertainty in the wild.

We repeated the monthly [2012–23 profiles](../../../data/historical-forcing-monthly-2011-2025.csv) in their observed order, with 0.2% annual residual fishing mortality. The reference assigns half the eggs to 5–15 m and half below 15 m. Juvenile exposure combines the two layers with weights 0.65 and 0.35. The [threshold calculation](renewal.csv) tracks each cohort through the cycle.

![Replacement thresholds by maturity and affected stage, and mature female numbers after 27 years from two starting densities](../../figures/baseline-stress.png)

- With only residual fishing, the reference maturity schedule requires **6.78** potential hatchlings. With egg and juvenile responses together this rises to **9.70**, or 40.4% hatch survival at 24 eggs. Switching to the length-based maturity schedule raises it to **12.23**, or 51.0%. An 8% fall from the assumed 13.2 would put this last case below replacement.
- With egg mortality alone, varying the share deposited below 15 m from 15% to 85% moves the requirement from **7.50 to 11.93**. The [wild egg evidence](../v1-oxygen/eggs.md) leaves both depth and search effort poorly constrained. Replacing the upper layer with 0–5 m at the 50% allocation gives 9.09 in place of 9.23.
- With the highest tested juvenile response midpoint, survival to hatch would have to exceed one at 24 eggs in each station panel, even without egg stress. In one panel even the [design ceiling](../conceptual-model.md) of 40 potential hatchlings was insufficient. At 13.2 potential hatchlings and with both responses, the [juvenile midpoint at replacement](midpoints.csv) ranges from **27.21 to 38.47 percentage points of oxygen saturation** across the two maturity schedules and three panels. This is a parameter of the assumed survival curve. It cannot be interpreted as a safe oxygen level.
- A **separate** 25% conditional loss during January–April for animals aged at least four years, repeated every 12, six or three years, raises the 6.78 requirement to **7.22, 7.68 or 8.70**, respectively. We turned off the direct oxygen responses for these runs. We estimated neither event frequency nor mortality transfer from tagged animals.

## Why positive growth at low density can coexist with decline

In the joint example the benign lifetime output is 1.974 daughters. With Beverton–Holt feedback on egg output, holding density at half of benign capacity multiplies output by 0.672. That reduces the low-density reproduction number from **1.361 to 0.915**. Holding the density input at 37.0% would give exact replacement. In the [dynamic calculation](regulated-stress.csv) the number of free swimmers changes every month, and cohorts already in the population take time to pass through.

At year 27 the same model gives 83.1% of the original mature females under benign conditions, 80.5% with residual fishing alone, and 40.8% with fishing and both oxygen responses. Starting at full equilibrium gives **52.4%** in the last case. Across eight combinations of maturity, feedback curve and affected stage at reference productivity, a half start gives **33.0–51.4%**. Starting the oxygen cycle in 2018 instead of 2012 changes the joint-response endpoints by at most 0.84 percentage points in the tested grid. These are finite-time results relative to each schedule's own benign equilibrium.

## Even the benign case can recover slowly

Hold capacity at 10,000 free swimmers of both sexes. Competition acting on egg production gives about 652 mature females and 3,685 incubating eggs at equilibrium. Acting on survival in the first two years gives 500 mature females and 5,579 eggs. Removing half the free swimmers while leaving the eggs untouched allows seven months of unaffected hatching. The mature female response takes years.

![Twenty-seven years of recovery after removing half the free swimmers, with two feedback curves and two stages affected by competition](../../figures/baseline-recovery.png)

Of [40 combinations](recovery.csv) at reference egg production and hatch survival, five recovered to at least 90% of the original mature females and stayed there at annual censuses through year 27. Halving the eggs as well reduced the count to four. None of the eight intermediate-productivity cases reached that criterion. These counts depend on the selected grid. One ten-year case had a weak local instability that [disappeared with slight variation in incubation time](methods.md#stability-and-timing).

### What does a count of 3,177 represent?

The [earlier historical example](../replacement.md) translated 3,177 animals at least 550 mm long into 19,924 free swimmers using a growing age distribution. Applying the same hypothetical count to each [benign equilibrium composition](size.csv) gives **14,035** under fertility feedback and **18,304** under juvenile feedback. Both imply **915 mature females**. Both selected groups are older than the competitive stage, so the same survival multiplier cancels from their ratio.

That cancellation relies on the equilibrium proportions, deterministic length at age and a common early penalty. Changing the length cut to 500 or 600 mm gives **707 or 1,238 mature females**. If 3,177 instead counts *all* free swimmers, the two reference compositions imply only **207 or 159**. None of these examples revises the historical estimate. The [scale checks](methods.md#absolute-size-and-relative-density) show why a single conversion factor cannot be transferred uncritically.

## What the oxygen profiles can tell us

Whole years reproduce the size of adjacent monthly changes better than independent calendar-month draws in all 28 comparisons averaged over zones. The comparison is less decisive for our primary outcome, the longest run of consecutive monthly observations below 40% saturation. In deep water the mean score improves slightly when one of the 12 years is withheld in turn, but whole years score better in only five years. In both 2014–23 panels, the advantage reverses when training is confined to earlier years.

![Deep-water monthly saturation and out-of-year errors under intact years and shuffled months](../../figures/baseline-oxygen.png)

The [order experiment](order.csv) shows why it matters how we summarise oxygen. With the joint response, averaging observations by calendar month before calculating survival gives **9.12** potential hatchlings for replacement. Applying the survival curves first and averaging the resulting monthly multipliers gives **9.80**. Replaying the full observations gives **9.70**. On average, rearranging intact years gives 9.72 and rearranging observations within each calendar month gives 9.80. The [paired difference](permutations.csv) is −0.0835 with Monte Carlo SE 0.0016. That precision concerns the permutation mean alone.

Shorter historical windows matter too. Repeating each consecutive three-year window gives **9.03–10.41**. Across the common 2014–23 calendar the requirement is 9.85 for all available stations and 10.17 for [six consistently sampled stations](../v1-oxygen/README.md). Neither series resolves hours of severe hypoxia or actual occupancy. Retain different exposure histories in further work and apply the stage response before pooling.

## What can move forward?

The [January continuation](methods.md#the-january-boundary) preserved the eggs, age structure, zones, maturity and marked animals of all 12 test histories. This provides a way to test dated hazards. It does not reconstruct family relationships or past demographic variation. A regulated historical model would need its own reconstruction.

The next scientific check is an [independent audit](review.md) of the stage timing, density calibration, oxygen substitutions and interpretation. Survey effort, habitat use and the relationship between interventions and exposure remain outstanding. No intervention was simulated in this baseline.
