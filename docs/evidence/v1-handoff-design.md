# Testing the transition from monthly expectations to individuals

*15 December 2026 · Phase 3C.3 · design before the replay*

The hindcast projects expected numbers. The management model needs actual individuals and a stock of eggs between laying and hatch. Starting a new population at the same total abundance and a stable age distribution can erase the effect of the preceding history. This engineering check asks whether we can preserve the history at the transition. It has no management actions, external estimates or new fit.

## Deterministic reconstruction

1. Retain the original monthly expectation calculation and visit weights. Record sex, age in months and zone at every month end by supplementing the survey lookups with zero-weight visits. Check the original survey matrices, November censuses and 2014 denominators against the frozen calculation.
2. At a start-of-month boundary recover mature and immature animals. In the primary grid, maturation is irreversible and no other demographic rate distinguishes mature from immature animals of the same sex and age within a zone. Thus the mature fraction in each cell equals the scheduled cumulative maturity. Recover still-incubating eggs by zone, depth and elapsed month from earlier female birthdays and cumulative exposure. Compare both totals with the traced monthly ledger.
3. At 1 January 2026 examine the consequences of restarting at the benign stable age distribution while preserving the same number of free swimmers. Retain both productivity settings. Compare mature females, animals younger than four, WHA allocation and capsules. Use the distribution of states already present in [Stage B](ckmr-freeze/README.md). This diagnostic cannot change a forecast or provide intervention weights.

## Stochastic replay

Use OpenPVA v2.4.0, one month per step. Carry the historical age, sex, maturity, zone and egg distribution into individual runs by randomised systematic rounding. Use 3,177 starting free swimmers as a common test size in every case. It is not a population estimate for those dates. Carry the number of eggs per free swimmer without rounding away the total residual in each cell separately. Keep historical hazards and movement at their prescribed monthly values. Track the animals mature at the boundary through all subsequent mortality, with newly maturing animals excluded from the marked group.

- Start on 1 November 2018 for neutral H0, H0 at replacement, HE, HJ, HA with four-, seven- and twelve-month windows, HM and HX with both productivity settings. Repeat HE and HJ from 1 November 2024. Ten cases thus include a direct November-to-November marked survival benchmark. HQ has the same latent dynamics as H0.
- Use central calendar and the nearest active structural levels to the reference parameters in the [evidence table](../../data/parameter-evidence.csv). Use the seven-month event window for HX. Use 256 independently initialised runs per case, one full year each. Check a small subset for serial and parallel identity with fixed seeds. Verify free-swimmer and capsule conservation and zero Bathurst occupancy throughout.
- Compare expected and mean realised total, maturity, female maturity, age below four, WHA allocation and capsules at four, seven and twelve months. Compare cumulative hatch and laying totals over the full interval, and the number of surviving original mature animals at twelve months. Check any discrepancy exceeding 4.5 Monte Carlo SEs. This threshold flags possible implementation errors across correlated comparisons. It does not imply biological equivalence. Report absolute errors, sampling precision and all flags.

Historical time series already include environmental change and interventions. Do not add oxygenation effects to measured oxygen or draw additional catastrophes on top of a dated event. The historical tests do not demonstrate that the prospective oxygen model is calibrated. Density dependence, genetic starting state, mating and source capacity remain distinct scientific questions.
