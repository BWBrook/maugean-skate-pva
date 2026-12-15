# Maugean skate PVA project state

*15 December 2026 · Phase 3C.2 complete · Stage B locked · Phase 3C.3 under way*

The [pre-fit protocol](docs/evidence/v1-conditional-protocol.md) was fixed at [6ffd1ae](https://github.com/BWBrook/maugean-skate-pva/commit/6ffd1ae9d8f02f767a15b202fc7621f6f9b40a07). The [forecast record](docs/evidence/v1-forecast/README.md) uses three monitoring years and the dated tags. The 2023–25 survey responses were physically absent from this fit. The [monitoring assessment](docs/evidence/v1-hindcast/README.md) scores the later block retrospectively. The [Stage B archive](docs/evidence/ckmr-freeze/README.md) preserves predictions under all seven hypotheses and the mixture. The three external CKMR estimates remain unseen and their [input rows](data/historical-auxiliary-targets.csv) remain empty.

**Assessment.** Following the [Fable results review](docs/evidence/phase3c-review.md#independent-review-of-the-empirical-results), the [technical report](docs/evidence/v1-hindcast-report.md) distinguishes the 2023 seasonal rebound from the later shift towards spring. The constant-rate comparator assigned the greatest probability to the three observed counts. All seven hypotheses failed the predeclared fixed reference check. Two pass under a longer event window or more survey variation. The alternative meanings of the 2014 population scale give non-overlapping 90% intervals for mean mature abundance. The [Stage B commit](https://github.com/BWBrook/maugean-skate-pva/commit/6f9650c7b275de571ca5b9147d2f8cae9c8bd715) precedes the independent results review and [additional experiments](docs/evidence/v1-review-experiments.md). The [diagnostics](docs/evidence/v1-diagnostics/README.md) show a 13.7 percentage point fall in the estimated probability of mature decline when intermediate productivity levels were added. The mortality evidence depends on transferring tag losses. The [next survey design](docs/evidence/v1-survey-design.md) identifies what public deployment data could resolve. Hold management ranking and external unblinding.

The [population transfer](docs/evidence/v1-handoff/README.md) reconciled every monthly step in 3,072 runs and reproduced both scale mappings in 1,080 archived states. A benign stable restart changes mature female abundance by over 10% in histories with 14.35% of the joint monitoring and tag weight. Carry the actual age, sex, maturity, zone and incubation distributions. The [oxygen audit](docs/evidence/v1-oxygen/README.md) finds substantial sensitivity to which stations represent the WHA and corrects the scope of the equilibrium offset. The [paired experiment](docs/evidence/v1-oxygen/population.md) records changes in mature abundance from −12.08 to +8.79% in HJ under the broad station substitution. Responses at the reference midpoint gave reductions near 5%. Keep the archived forecasts separate from these sensitivity tests.

## Current evidence

- The [verification report](docs/evidence/v0-verification-report.md) records 28 passing integration checks with OpenPVA v2.4.0 at [4ae7f58](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2). The separate [protocol tests](scripts/check_v1_protocol.R) check exhaustive and accelerated fits, timing, leakage, score increments and worker parity.
- The [data audit](docs/evidence/v1-historical-data.md) reconciles published size and site denominators, six logger series and dated outcomes for 25 tagged skates. The [source manifest](data/source-manifest.csv) pins nine public inputs.
- The [synthetic study](docs/evidence/v1-synthetic-recovery-report.md) shows confounding among productivity, selectivity and early mortality. With equal site effort H0 and HM have the same primary likelihood. Fable's [methods review](docs/evidence/phase3c-review.md) supports a descriptive check subject to safeguards. The separate 600-dataset calibration and 200 fixed-parameter controls are complete. An [independent replication](docs/evidence/v1-synthetic-recovery-report.md#6-independent-replication-of-the-prior-ranks) used 1,000 fresh histories. Survival rank calibration was close to nominal. A modest imbalance remains for growth in training.
- OpenAI Codex now leads implementation. Gemini 4 Neon led through 3C.1. Barry retains scientific oversight. Claude Fable 5.2 reviewed both the methods and the locked results. The [engine backlog](docs/openpva-v2.5-backlog.md) remains separate.

## Sequence

| Phase | Status and record |
|---|---|
| 0–1 | Public project, [archive catalogue](docs/evidence/archive-catalogue.csv) and [literature review](docs/evidence/literature-2023-2026.md) complete |
| 2 | [Independent design reviews](docs/evidence/phase2-cross-lab-review.md) and [simulation blueprint](docs/evidence/conceptual-model.md) complete |
| 3A–3B.1 | Annual and monthly prototypes, accounting, common random numbers, oxygen compartments and historical data assembly complete |
| 3C.1 | [First synthetic pilot and monthly scaffold](https://github.com/BWBrook/maugean-skate-pva/tree/b7c649e) complete |
| 3C.1b | Revised likelihoods, recovery, power, reference calibration and methods review complete. Integrated forecast calibration and fixed controls complete |
| 3C.2 | [Three-survey forecasts](docs/evidence/v1-forecast/) and [full-history predictions](docs/evidence/ckmr-freeze/) frozen. Results reviewed. No [external comparison](docs/evidence/ckmr-preregistration-lock.md) yet |
| 3C.3 | [Survey support and input checks](docs/evidence/v1-survey-design.md) specified. [Individual replay](docs/evidence/v1-handoff/README.md) complete under the [recorded design](docs/evidence/v1-handoff-design.md). Do not use monitoring weights directly as intervention weights |
| 3D | Value of information and genetics remain deferred |

See the [study plan](docs/plan.md) and [reproduction guide](docs/evidence/v1-reproduction.md). The study uses public data only. Original documents, bulk simulations and local working notes remain outside Git. No manuscript or policy brief is in preparation.
