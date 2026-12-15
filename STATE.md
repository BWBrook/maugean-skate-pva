# Maugean skate PVA project state

*15 December 2026 · Phase 3C.3 · historical assessment and transfer tests complete · Stage B frozen*

**Decision.** Retain the population and egg history. Keep management rankings and the external comparison on hold. The [monitoring assessment](docs/evidence/v1-hindcast-report.md) has limited predictive skill, and [oxygen exposure](docs/evidence/v1-oxygen/README.md) depends on which stations stand in for occupied habitat. Historical model weights cannot supply probabilities for management effects.

An [independent transition review](docs/evidence/phase3c-review.md#independent-review-of-the-transition-to-individuals-and-future-exposure) identified further checks on history transfer and spatial coverage. The [exposure experiment](docs/evidence/v1-oxygen/sensitivity/README.md) identifies sensitivity to the depths and stations sampled. A short [exploratory check](docs/evidence/v1-oxygen/sensitivity/depth-design.md) will separate the warm-season result from the assumed juvenile depth weights.

## Main findings

- **Monitoring.** A rise across shared seasons in 2023 was followed by a shift towards spring. A constant catch rate with variable annual counts gave the three held counts greater joint probability than any biological model. All seven hypotheses failed the fixed reference check. Changing the event window or survey dispersion changes that conclusion for two of them. The tags do most of the work in selecting an adult mortality event. Its transfer to the population is uncertain.
- **Scale and trend.** The two interpretations of the 2014 abundance estimate give non-overlapping 90% intervals for mean mature abundance. Allowing intermediate productivity levels [reduced the probability of mature decline by 13.7 percentage points](docs/evidence/v1-diagnostics/README.md). Both the productivity distribution and the treatment of the tagged animals matter.
- **Population transfer.** The [individual replays](docs/evidence/v1-handoff/README.md) reconciled every monthly step in 3,072 runs. Both scale mappings were recovered for 1,080 archived states. A new stable population with the same total changes mature female numbers by over 10% in histories with 14.35% of the conditional weight. Preserve composition, including eggs. A replay of expectations cannot recover past demographic variance or family histories.
- **Oxygen.** The [station experiment](docs/evidence/v1-oxygen/population.md) changes the oxygen inputs alone over 2014–23. Under a juvenile response the mature endpoint changed by −12.08 to +8.79% with six stations and the original depth layers. At the reference midpoint it fell by about 5% under either productivity setting. The original 44.8% offset bound has a specific demand denominator and spatial scale. It cannot decide a management comparison.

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
| 3C.3 | [Survey support and input checks](docs/evidence/v1-survey-design.md) specified. [Individual replay](docs/evidence/v1-handoff/README.md) complete under the [recorded design](docs/evidence/v1-handoff-design.md). [Station sensitivity](docs/evidence/v1-oxygen/population.md) complete. [Exposure grid](docs/evidence/v1-oxygen/sensitivity/README.md) complete. Depth-weight check under way |
| 3D | Value of information and genetics remain deferred |

See the [study plan](docs/plan.md) and [reproduction guide](docs/evidence/v1-reproduction.md). The study uses public data only. Original documents, bulk simulations and local working notes remain outside Git. No manuscript or policy brief is in preparation.
