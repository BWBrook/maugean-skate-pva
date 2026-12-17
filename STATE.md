# Maugean skate PVA project state

*17 December 2026 · Phase 3C.4 ready for independent review · Stage B frozen*

**Decision.** Retain the population and egg history. Keep management rankings and the external comparison on hold. The [monitoring assessment](docs/evidence/v1-hindcast-report.md) has limited predictive skill, and [oxygen exposure](docs/evidence/v1-oxygen/README.md) depends on which stations stand in for occupied habitat. Historical model weights cannot supply probabilities for management effects.

## Baseline ready for review

The [demographic and environmental experiments](docs/evidence/baseline/README.md) are complete. The next step is the [independent review](docs/evidence/baseline/review.md) before substantial stochastic projections. The [reproduction guide](docs/evidence/baseline/reproduce.md) separates the new OpenPVA 2.4.1 work from the historical analysis on 2.4.0. The [OpenPVA checks](docs/openpva-v2.5-backlog.md) close V25-05 through V25-08 for this study.

- **Recovery and replacement.** The reference model with egg and juvenile oxygen losses can replace itself at low density under repeating 2012–23 profiles. With Beverton–Holt feedback on egg production and half of every benign equilibrium cohort initially present, mature females fell from 50% to 40.8% of their benign equilibrium in 27 years. The [stages and rates](docs/evidence/baseline/methods.md) are assumptions. These trajectories concern constructed populations.
- **Age structure and size.** A hypothetical count of 3,177 fish at least 550 mm long implies about 14,035 or 18,304 free swimmers in two regulated equilibrium populations. Both imply 915 mature females under the assumed common early mortality. The [historical translation](docs/evidence/replacement.md) differed. An abundance conversion depends on the assumed composition.
- **Oxygen.** Whole years predicted the size of adjacent monthly changes better than shuffled calendar months. Skill for the longest run of observations below 40% was inconsistent. Applying survival curves to a calendar-month average can give a materially different threshold from applying them separately at each observed exposure.
- **January restart.** All 12 [dated histories](docs/evidence/baseline/calendar.csv) continued across January 2026 with their egg and population composition retained. The assigned 2012 analogue tests continuity. Density feedback belongs in any new regulated history from its start.

## Evidence still needed

Survey effort details remain outstanding. No additional deployment data have entered the analysis. Keep exact locations and original identifiers with the custodians.

1. **Survey design first.** Confirm how mean soak was calculated and how the filtered deployments were selected. The [duration analysis](docs/evidence/v1-effort/README.md) gives a simple first check with the count of 2022 deployments lasting at least an hour. Recover the [six years of net effort](docs/evidence/v1-survey-design.md), including zero catches, and link the size and sex of each catch. Do seasons, depths, soak times and areas overlap enough for a common comparison? If only grouped data are available, start with comparable gear and effort in shared winter and spring strata. Check support before fitting a new model.
2. **Habitat at each stage.** Separate juvenile detections and search effort from capsule searches and condition. Include the shallows, seasonal coverage and local bottom conditions. Compare the exposures at occupied depths with the one persistent deep station in each of Swan Basin and the WHA. A higher priority for one station or intervention cannot be inferred from the current profiles.
3. **External assessment separately.** Before any comparison, establish what population, maturity, interval and survival quantity is being reported, and record prior exposure by analyst. The archived predictions remain available for compatible quantities.

## Main findings

- **Monitoring.** A rise across shared seasons in 2023 was followed by a shift towards spring. A constant catch rate with variable annual counts gave the three held counts greater joint probability than any biological model. All seven hypotheses failed the fixed reference check. Changing the event window or survey dispersion changes that conclusion for two of them. The tags do most of the work in selecting an adult mortality event. Its transfer to the population is uncertain.
- **Effort.** The 2014 mean of 2.7 hours conflicts with the stated two-hour limit. If the 2022 maximum was five hours or less, a common nondecreasing concave duration response cannot erase the three later increases in observed catch per unit of effort. At least 234 of 420 filtered 2022 deployments lasting an hour would also suffice without an upper limit. These are conditional bounds, with individual durations unknown. The analysis holds catches fixed.
- **Scale and trend.** The two interpretations of the 2014 abundance estimate give non-overlapping 90% intervals for mean mature abundance. Allowing intermediate productivity levels [reduced the probability of mature decline by 13.7 percentage points](docs/evidence/v1-diagnostics/README.md). Both the productivity distribution and the treatment of the tagged animals matter.
- **Population transfer.** The [individual replays](docs/evidence/v1-handoff/README.md) reconciled every monthly step in 3,072 runs. Both scale mappings were recovered for 1,080 archived states. A new stable population with the same total changes mature female numbers by over 10% in histories with 14.35% of the conditional weight. Preserve composition, including eggs. A replay of expectations cannot recover past demographic variance or family histories.
- **Oxygen.** The [station experiment](docs/evidence/v1-oxygen/population.md) changes the oxygen inputs alone over 2014–23. Under a juvenile response the mature endpoint changed by −12.08 to +8.79% with six stations and the original depth layers. At the reference midpoint it fell by about 5% under either productivity setting. The original 44.8% offset bound has a specific demand denominator and spatial scale. It cannot decide a management comparison.
- **Season and depth.** In [82,080 historical projections](docs/evidence/v1-oxygen/sensitivity/README.md), four hypotheses gave zero change in mature abundance. In the juvenile model the mid-layer response partly reflects an imposed 65% coefficient. In [3,510 additional projections](docs/evidence/v1-oxygen/sensitivity/depth-seasons.csv) the strongest response across zones remained in November–April when the depth weights were equal or reversed. The leading zone changed in 20 of 30 histories. Egg responses can change season and depth. The [source audit](docs/evidence/v1-oxygen/eggs.md) corrects the wild egg denominator. Two of the three field eggs initially classified as live were found shallower than 4 m, outside the two modelled layers.
- **Census timing.** The [timing study](docs/evidence/v1-oxygen/sensitivity/timing/README.md) covered 30,564 paired comparisons. Holding oxygen constant within years left a small warm-season advantage for juveniles. Swapping half-years reversed the leading season in all 270 settings. Changing the depth allocation of new eggs switched the leading season in 52 of 66 egg-only settings. Changes to egg survival during 2021–23 could not affect the January 2024 mature count under the assumed maturation schedule.

## Evidence and safeguards

- The [pre-fit protocol](docs/evidence/v1-conditional-protocol.md) preceded the [three-survey forecasts](docs/evidence/v1-forecast/README.md). The 2023–25 response rows were absent from the fit. Analysts already knew the published patterns. The [three-survey assessment](docs/evidence/v1-hindcast/README.md) is retrospective.
- The [Stage B archive](docs/evidence/ckmr-freeze/README.md) was [committed before external comparison](https://github.com/BWBrook/maugean-skate-pva/commit/6f9650c7b275de571ca5b9147d2f8cae9c8bd715). All three [external targets](data/historical-auxiliary-targets.csv) remain empty. Follow the [estimand and exposure rules](docs/evidence/ckmr-preregistration-lock.md) before any unblinding. Later work cannot change the forecasts.
- [28 integration checks](docs/evidence/v0-verification-report.md) passed against [OpenPVA v2.4.0](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2). The [reproduction guide](docs/evidence/v1-reproduction.md) covers the [one-command public check](scripts/check_public_evidence.R), the [source manifest](data/source-manifest.csv) and full runs. The [general engine backlog](docs/openpva-v2.5-backlog.md) stays separate.
- The [synthetic study](docs/evidence/v1-synthetic-recovery-report.md) tests recovery and confounding, including H0 and HM equivalence at equal effort. An independent replication of 1,000 histories gave survival rank calibration close to nominal. A modest training imbalance remains for growth.
- OpenAI Codex leads implementation. Gemini 4 Neon led through 3C.1. Claude Fable 5.2 provided independent [scientific reviews](docs/evidence/phase3c-review.md). Barry retains scientific oversight and initiates any manuscript or policy brief.

## Sequence

| Phase | Status and record |
|---|---|
| 0–1 | Public project, [archive catalogue](docs/evidence/archive-catalogue.csv) and [literature review](docs/evidence/literature-2023-2026.md) complete |
| 2 | [Independent design reviews](docs/evidence/phase2-cross-lab-review.md) and [simulation blueprint](docs/evidence/conceptual-model.md) complete |
| 3A–3B.1 | Annual and monthly prototypes, accounting, common random numbers, oxygen compartments and historical data assembly complete |
| 3C.1 | [First synthetic pilot and monthly scaffold](https://github.com/BWBrook/maugean-skate-pva/tree/b7c649e) complete |
| 3C.1b | Revised likelihoods, recovery, power, reference calibration and methods review complete. Integrated forecast calibration and fixed controls complete |
| 3C.2 | [Three-survey forecasts](docs/evidence/v1-forecast/) and [full-history predictions](docs/evidence/ckmr-freeze/) frozen. Results reviewed. No [external comparison](docs/evidence/ckmr-preregistration-lock.md) yet |
| 3C.3 | [Survey input checks](docs/evidence/v1-survey-design.md) and [duration bounds](docs/evidence/v1-effort/README.md) complete. [Individual replay](docs/evidence/v1-handoff/README.md), [station comparison](docs/evidence/v1-oxygen/population.md), [exposure and depth checks](docs/evidence/v1-oxygen/sensitivity/README.md), [timing and egg allocation](docs/evidence/v1-oxygen/sensitivity/timing/README.md) complete. V2–V3 comparisons deferred |
| 3C.4 | [Baseline and stress tests](docs/evidence/baseline/README.md) complete on OpenPVA 2.4.1. [Independent review pending](docs/evidence/baseline/review.md) |
| 3D | Value of information and genetics remain deferred |

See the [study plan](docs/plan.md) and [reproduction guide](docs/evidence/v1-reproduction.md). The study uses public data only. Original documents, bulk simulations and local working notes remain outside Git. No manuscript or policy brief is in preparation.
