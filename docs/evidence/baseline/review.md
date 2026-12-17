# Independent review request for the demographic baseline

*17 December 2026 · Phase 3C.4 · Brief for Claude Fable · Review pending*

Please make a read-only assessment of whether the demographic baseline and environmental stress tests are sound enough to underpin subsequent scenario design. Work from the supplied public files. **Keep CKMR sealed.** Do not look up external results, open the frozen prediction archive, use correspondence or private files, contact anyone, fit the survey data or run management scenarios. Report prior exposure to external results, if any, without disclosing them.

Distinguish errors that could change a scientific conclusion from limitations that can be reported or explored later. Please state which calculations you independently derived or ran and which you could assess only from the supplied material. A concrete counterexample or minimal test will help resolve any disagreement.

## Suggested reading order

1. Start from the [original questions](design.md), the [additional timing and stress tests](followup.md) and the [size and order controls](controls.md). The latter two records are exploratory. Sketch your own expected results before reading ours.
2. Inspect the [age schedules](../../../data/vital-rates.csv), [parameter table](../../../data/parameter-evidence.csv), [monthly projection](../../../R/baseline_projection.R), [regulation](../../../R/baseline_regulation.R), [next-generation calculation](../../../R/baseline_renewal.R), [timing variation](../../../R/baseline_timing.R), [oxygen scoring](../../../R/baseline_oxygen.R), [restart](../../../R/baseline_restart.R) and [individual feedback](../../../R/baseline_individual.R).
3. Check the [calculations](methods.md), [results](README.md) and any numerical records needed to challenge them. The [reproduction guide](reproduce.md) explains what each test executes. The [numerical revision](https://github.com/BWBrook/maugean-skate-pva/tree/ffb8981593803e5339078dc2b1e4fef1d4598576) fixes the code, records and figures reviewed here.

## Questions worth an independent calculation

1. **Replacement and timing.** Trace a newly laid egg through its first reproductive birthday. Check whether the phase, origin, survival, sex and movement conventions give the intended next-generation operator. Do the annualised growth factor, reproduction number and local stability statistic have distinct and defensible interpretations? Examine the complex roots, including sensitivity to the seven-month delay.
2. **Density and abundance.** Derive the mortality and fertility multipliers at replacement. Check when the two placements are equivalent and when their transients can differ. Does the use of a common capacity or a gear-based denominator inadvertently determine an interpretation? Challenge the cancellation in the mature-female calculation and the meaning of recovery at the horizon.
3. **Environment.** Are the held-year scores fair to both generators? Check marginal preservation, treatment of runs crossing calendar boundaries, common station coverage, chronology, dependence and exposure averaging. Does the permutation comparison identify the effect ascribed to it? Which inferences would survive alternative deposition and juvenile depth use?
4. **Transfer.** Try to falsify the restart, especially maturity, pre-existing eggs, old marks and the date of mortality. Does the independent calculation of the month-seven discrepancy include the right variance? Assess what the strict accounting, reset and serial/parallel tests leave unchecked.
5. **Decision.** Identify the strongest supported biological statement, the most consequential unsupported assumption and the smallest useful experiment before further simulations. Say explicitly which, if any, uses should wait.

Please lead with a judgement on readiness and any blocking defects. For each material finding give its consequence, a file or calculation that demonstrates it, and a proposed resolution. Separate software verification, ecological plausibility and the limits of inference from the short monitoring record.
