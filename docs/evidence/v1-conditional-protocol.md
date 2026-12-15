# V1 conditional hindcast protocol

*15 December 2026 · amendment recorded before fitting the monitoring catches*

**Question.** Given three previous surveys, dated tag histories, observed oxygen and the later survey designs, which aspects of the 2023–25 catches could the model have predicted? How far do those observations constrain adult abundance, trend and survival?

This is a retrospective conditional check. The survey outcomes were known when the hypotheses were designed. Only the distinct [CKMR comparison](ckmr-preregistration-lock.md) is reserved for an external test. No candidate receives extra weight for having reproduced an observed decline during development. The [methods review](phase3c-review.md) and [synthetic experiments](v1-synthetic-recovery-report.md) explain the changes to the [earlier specification](https://github.com/BWBrook/maugean-skate-pva/blob/b7c649e/docs/evidence/v1-historical-data.md).

## Population process

The [monthly projection](../../R/historical_v1.R) starts on 1 November 2004. It tracks expected counts by sex, age in months and zone, the mature subset of each cell and seven monthly cohorts of mid-depth and deep capsules. The starting age distribution is the stable eigenvector of the benign delayed schedule, scaled to one free swimmer. Share across Table Head, Swan Basin and WHA starts at 55/25/20. Monthly survival, movement, ageing, irreversible maturation, hatch and laying precede each end-of-month survey. Females lay on age anniversaries. Eggs laid at the end of July encounter seven months of oxygen from August through February. A November census precedes that month's transitions.

This is a density-independent expectation model for conditioning a short history. It shares life tables and vital-rate functions with the OpenPVA prototypes. It omits demographic and environmental process noise conditional on the inputs, mate limitation, density feedback and pedigree effects. Resulting intervals are conditional on that simplification. A proxy for a known threat cannot establish its causal effect.

Each hypothesis has two equally weighted productivity settings. The operational schedule has 24 eggs per mature female, 0.85 breeding probability, benign hatch probability 0.55 and $R_0=1.9743$. The second setting divides hatch probability by the operational $R_0$, giving about 0.27858 and benign replacement. It rebuilds the stable age distribution. Both settings then receive the same historical gillnet schedule. Replacement is defined before this extra mortality. The baseline expected catch-rate ratio in 2025 relative to 2014 is 2.350 or 0.833, respectively, under the central calendar and reference retention. This illustrates why a single background can force an apparent mechanism.

The [input data](v1-historical-data.md) include empirical oxygen from October 2011. Only the mid and deep strata affect V1 rates. Oxygenation and farm load are annotations where oxygen is observed. Unresolved local stress can coincide with a monthly oxygen response. A shared excess mortality parameter in HX permits such coincidence without identifying distinct causes.

| Hypothesis | Additional process in the primary comparison | Rows per calendar and active event window |
|---|---|---:|
| H0 | Gravity movement with stationary shares, common age-specific mortality, stable catchability | 270 |
| HE | Capsule survival over seven monthly exposures. Midpoint 20–45% saturation at 11 levels | 2,970 |
| HJ | Oxygen-dependent survival below 48 months. Midpoint 10–52% at 15 levels, 65/35 weighting of middle and deep oxygen | 4,050 |
| HA | Cumulative excess mortality at ages ≥48 months, 0–0.85 at 11 levels | 2,970 |
| HM | Tilt movement destinations towards higher local oxygen, 0–0.30 per pp at 11 levels | 2,970 |
| HQ | Oxygen and spring availability plus a size-specific oxygen response below 600 mm | 40,500 |
| HX | Six egg midpoints, six excess mortality levels and five spring responses. No imposed early recruitment pulse | 48,600 |

The [structural grid](../../R/v1_library.R) assigns equal prior probability to listed levels within a hypothesis. Responses are discrete design choices. Their endpoints are sensitivity assumptions. All rows cross 15 retention midpoints (480–620 mm at 10 mm spacing), nine slopes (0.010–0.050 per mm) and two productivity settings. HQ multiplies vulnerability by $\exp(\beta_D D + \beta_S I_{\rm spring} + \beta_J D I_{L<600})$, where $D=(45-\overline{O})/20$ and $\overline{O}$ is the zone's mean of mid and deep saturation in percentage points. Spring is September–November. The oxygen and spring grids span −1.5 to 2 with five and four equally spaced values respectively, each augmented by zero. The size interaction spans −1.5 to 1.5 at five levels.

Three calendars and three windows for HA and HX give 33 components and **616,410 structural rows**. One global calendar and one window apply to the entire series. The prior gives 1/6 each to HE, HJ, HA, HQ, HX and the combined H0/HM family. H0 and HM each receive 1/12. Their expected total and size counts and their tag likelihoods coincide under uniform site effort. This identity is checked across all rows. Site diagnostics can differ.

## Observation law

### Annual filtered catch

The [effort file](../../data/historical-survey-effort.csv) contains design variables. Each sampled season has one representative month under the central (Jan, Apr, Jul, Oct), early (Jan, Mar, Jun, Sep) or late (Feb, May, Aug, Nov) calendar. Missing seasons contribute nothing. In 2024 all three calendars use August, September and October. The proxy gives each listed month equal effort within a year. Calendar weights start equal. A spring response has particularly little information in the training design.

Let $V_y$ denote total expected vulnerability integrated over survey occasions, locations, lengths and sexes, using a logistic retention curve and any availability response. Given deployment count $d_y$, average soak duration $h_y$ and a nuisance reference rate $r$, the negative-binomial count mean is

$$\mu_y = r d_y h_y^\delta h_{2014}^{1-\delta} V_y/V_{2014}.$$

The observed 2014 catch is a response, never a divisor. The rate $r$ has a log-uniform prior from 0.001 to 2, integrated by 97 log-midpoint nodes. Count variance is $\mu_y+\mu_y^2/k$. The global soak exponent has equal mass at 0, 0.5 and 1. The annual size $k$ has equal mass at 2, 6 and 20. Holding the 2014 scale fixed makes the change from catches per deployment to catches per net-hour explicit. For instance, 2024 relative to 2014 is 0.666 per deployment and 1.198 per net-hour, using rounded mean soak.

### Length and location

The probability of a measured skate below 600 mm is the ratio of expected selected small fish to all selected fish. Given the length sample size, use a beta-binomial with global concentration 20, 80 or the binomial limit, equally weighted. This assumes measurements within the annual catch pool are representative of the modelled catch. It does not require the size sample and filtered count to be the same size. The [sensitivity analysis](../../R/v1_sensitivity.R) replaces both the numerator and denominator with the alternative Appendix 1 classification. Figure 2 histograms by sex, ages inferred from length, report means, seasonal CPUE and peak seasons remain dependent diagnostics.

The primary likelihood excludes site composition because site-specific effort is unavailable. The WHA share among WHA and Table Head is a diagnostic under equal exposure. A sensitivity adds the focal conditional beta-binomial with concentration 5, 20 or 100. Other catches are left unassigned. The site and size margins can contain the same animals, so the product of the two likelihoods in this sensitivity is a working approximation. Sex ratios and same-site recaptures spanning the split supply no likelihood.

### Dated tag outcomes

The [event model](../../R/v1_telemetry.R) uses daily risk intervals and right-censors monitoring exits. A day survived contributes $\log S_d$, and an observed death contributes $\log(1-S_d)$. A common 0.695 background annual survival refers to the tagged size class, including ordinary hazards. Tag hazards are independent of truncation in the projected age distribution. This prevents a synthetic old cohort from creating deaths in the tag data.

HA and HX apply the same cumulative excess loss to tagged individuals and to the susceptible population. This transfer is an assumption. Alternatives have equal initial weight over January–April, January–July and a constant daily excess across November 2018–October 2019. The first two use equal log survival increments per active month. Outside HA and HX, excess is zero. Tag exposure ends on 27 October 2019. The fitted event likelihood contains neither a Kaplan–Meier penalty nor an additional prior based on the deaths.

## What is frozen before scoring

1. Fit to **2014, 2021 and 2022** and the tag histories. Read only the first three survey records. Predict 2023–25 conditional on effort and environmental history. Save count distributions, small-fish and WHA probabilities, seasonal expectations, model components, nuisance marginals, baseline filters and SHA-256 digests. Site marks and length sample sizes for the last three years are absent from this step. Commit the forecast summaries before running the score step.
2. Reveal the held-out sample sizes to evaluate conditional mark distributions. Report the joint log predictive mass of all three counts, the incremental mass for the three size counts given the counts, and their sum. This is the difference of integrated log evidences, with the same global parameters shared over years. Site diagnostics are excluded. Design probabilities for the raw pool and subsampling cancel between candidates conditional on the counts. Higher log scores are better. Compare the full mixture, H0 and every component family with and without tags. The tag likelihood appears once in training and cancels from the increment conditional on a parameter row.
3. For counts alone include a constant-rate negative binomial and a zero-drift random walk in log rate. Both share the rate prior, size and exposure grids. The walk uses annual standard deviation 0.15, 0.35 or 0.70 with equal weight, scaling by the square root of elapsed years. Propagate its distribution on a log-rate mesh of 0.05 from −24 to 19, checking mass closure. The first gap is seven years. Evaluate 95% pointwise predictive coverage descriptively. A single three-year block is insufficient for a selection rule.
4. Summarise the probability of a rebound in aggregate filtered catches per nominal net-hour. Check all three later years above 2022, 2024 at or above 2014, and both conditions jointly. These contrasts were motivated by the known record. They are descriptive, with Monte Carlo standard errors from eight disjoint batches. They are not tests of recovery in abundance.
5. Retain all seven full-period fits, including poor fits. Report prior, survey-only and survey-plus-tag predictions for both abundance interpretations. Publish the [CKMR prediction freeze](ckmr-preregistration-lock.md) before any external comparison. Never use the held-out score or an external outcome to retune this comparison.

## Absolute fit and sensitivity

The [refitted bootstrap](../../R/v1_reporting.R) is a **separate fixed-law diagnostic**. It assesses the central calendar, January–April event, linear soak, $k=6$ and length concentration 80. It profiles the rate continuously within its bounds and refits every structural choice in each of 4,999 replicates per distinct response family. H0 and HM share the same test. Synthetic extra catches and measurements come from one raw catch pool. Synthetic monitoring exits use a net 348-day probability of 0.41 in the absence of death.

The discrepancy sums negative-binomial count deviance, size Pearson residual squares with beta-binomial variance, and squared tag residuals divided by expected failures in four fixed time blocks (Nov–Dec, Jan–Apr, May–Jul, Aug–Oct). The Monte Carlo tail probability is $(1+\#\{T^*\ge T\})/(B+1)$. Flag $p<0.05$ for the reference law and mark exact binomial simulation intervals straddling 0.05. Component tail probabilities help locate misfit. No familywise claim follows. A non-rejection can reflect low power. This diagnostic does not calibrate the whole integrated model or justify discarding hypotheses from the prediction archive.

Repeat with 1,999 replicates for each diffuse ($k=2$, concentration 20), tight ($k=20$, concentration 320) and survey-only setting. For HA and HX repeat with January–July and year-round windows. A concave likelihood bound accelerates the search. Exhaustive checks cover all rows on twelve synthetic datasets per family. The [calibration study](../../scripts/run_v1_calibration.R) separately tests the final integrated forecast, using new simulated surveys.

The integrated analysis reports sensitivity to fixed nuisance levels, alternative tag fates and background survival, adding site composition, each productivity regime and restricting each active grid to its central half. The structural checks use **22 settings** under one common central calendar and January–April window, including the reference. They test the alternate size source, 5% and 10% length CV, two opposite effort steps (WHA to Table Head ratio 0.5 and 2, changing in 2022), two gillnet treatments, the acute hazard starting at 620 mm, earlier zone climatology, ±1 conversion RMSE, two deposition depths, four longevity choices, growth-based maturity, two Chao cutoffs and the exploratory HX pulse. They are reported separately from the primary mixture.

## Interpretation limits

A posterior weight here measures relative predictive support under an explicit, finite set of assumptions. It cannot establish cause or supply policy weights. A good score for catch can coexist with a poor reconstruction of population size. Differences between absolute-scale branches, failure of common observation laws and discrepancies in auxiliary data must remain visible when judging readiness for management scenarios. See the [execution instructions](v1-reproduction.md).
