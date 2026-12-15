# Post-lock checks prompted by the V1 review

*15 December 2026 · after the monitoring analysis and [Stage B](ckmr-freeze/README.md) · exploratory*

These checks use the six surveys already examined. They have no withheld empirical outcomes. They cannot replace the [protocol](v1-conditional-protocol.md), the locked forecasts, or their scores. No external result is consulted. The two central questions are whether the available surveys distinguish productivity levels within a wide gap, and whether evidence for adult mortality survives once every mechanism can explain the tagged deaths.

## Checks of the existing evidence

- Decompose the decline probability by the two productivity settings, and the variance of log abundance by the anchor and latent state. Compare a shared 2019 excess, independent tag and population excesses, and excess confined to the tags within HA and HX. Keep the original windows and the same prior on each excess. These new comparisons use the [archived masses](ckmr-freeze/state-probabilities.csv) and do not replace the seven original hypotheses.
- Count the mid-depth and deep oxygen cells actually shifted by ±1 conversion RMSE. Check the first possible response of the 7-month egg cycle and the last November census exposed to it.
- Examine the sex-specific length distributions at the ten archived cuts. Compare the observed bin bounds to expectations averaged using the original full-history weights. Include all structural rows, check the recorded modes and vary individual length CV from 0 to 5% and 10% with the original weights held fixed. These are conditional expectations, with no replicate sampling error added. The choice of examples was informed by the observed discrepancies. No significance test is intended.

## Additional model runs specified after review, before the new runs

**Productivity.** Use 17 equally weighted levels of log benign hatch probability, from replacement to the operational setting, to span the original gap. For index $u=0,1/16,\ldots,1$, use $H=H_{rep}(H_{op}/H_{rep})^u$. Rebuild the age distribution at each point and retain the gillnet schedule. All other structural grids, hypothesis weights, calendars, windows and observation laws are unchanged. Report the two endpoints alone as a replication, the nine even-indexed levels, and all 17. These are finite priors. Also weight the 17 levels in proportion to $H$ to approximate uniform weighting on the original hatch scale. Compare $P(\lambda<1)$ and $P(\lambda<0.95)$, the distribution of annual growth rates on either side of one, and the integrated held-block score. If the nine- to 17-level change in the pooled decline probability exceeds 0.03, add 33 levels to diagnose grid dependence.

**Dispersion.** Repeat those comparisons with the original count sizes 2, 6, 20 augmented by 1 and the original length concentrations 20, 80 and infinity augmented by 10. Give equal prior weight to all four levels within each axis. Report weight on the new levels. Do not choose an observation law by its fit to these six surveys.

**Common excess.** Return to the two original productivity settings. Apply the 11 HA excess levels with the three original time windows to all families. With equal site effort, neutral, movement and adult event now collapse to one family. The five distinct possibilities are a common adult event alone or combined with HE, HJ, HQ or the original HX egg and spring grid. Assign these five families equal weights. Compare the original and extended dispersions. The original scientific question about transfer remains separate from this comparison among shared-event families.

**Evidence accounting.** Report the log evidence ratio for replacement versus operational productivity under counts alone, adding the measured length class and then tags, with the soak exponent either integrated or fixed at each level. Use the original three-survey and six-survey partitions. A block score reflects the later data under the model, with no new holdout claim.

The adviser anticipated a change of more than ten percentage points in the decline probability with graded productivity and expected all common-event weights to return to within a factor of two of their priors. These are conjectures. The results of the added studies cannot be used for external-model selection or management weights.

## Independent calibration replication specified after the first 800 histories

The [first integrated experiment](v1-synthetic-recovery-report.md#5-integrated-forecast-check) produced 169/200 central randomised survival ranks for prior-generated training histories. To distinguish Monte Carlo variation from a repeatable problem, run exactly **1,000 new prior histories** with independent seeds 31,000,001–31,001,000. Do not extend this run based on its results. Use the full original 616,410 structural rows and nuisance levels. Assess the three-survey training distribution and the six-survey distribution on each of the same 1,000 histories. These are paired comparisons. The 200 earlier prior histories stay separate.

Report the 5–95% randomised rank band, Monte Carlo SE, rank histogram and inclusive central interval coverage for endpoint growth and mature survival. Check a separate implementation of the count integral against the original R functions and replay a sample of the first experiment's ranks before the new run. Do not change any prior, forecast or target in response. This diagnostic tests calculation and calibration under the generating design. It cannot establish adequacy of that design in Macquarie Harbour.
