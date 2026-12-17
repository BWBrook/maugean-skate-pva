# Maugean skate population viability analysis

This project uses public evidence to study *Zearaja maugeana* in Macquarie Harbour, Tasmania. The central question is which management options would perform well across plausible biology, oxygen dynamics and monitoring assumptions. Bathurst Harbour is an isolated exploratory branch.

**Research in progress.** The [project state](STATE.md) records completed tests and outstanding decisions. The analyses here are conditional research results. They have not been peer-reviewed or adopted as a management assessment.

## Can the population recover?

The [demographic baseline and oxygen stress tests](docs/evidence/baseline/README.md) show why replacement at low density can coexist with decline from half of benign carrying capacity. The model's answer depends on which life stages experience competition and low oxygen. These experiments use constructed populations and repeated historical profiles. The [independent review](docs/evidence/baseline/review.md) is pending.

## What the monitoring analysis found

The [six-survey assessment](docs/evidence/v1-hindcast-report.md) separates a rise across shared seasons in 2023 from a later shift towards spring. A constant rate with variable annual counts predicted the next three counts better than any of the biological hypotheses. [Bounds on the effect of net duration](docs/evidence/v1-effort/README.md) show how the number of nets fished for at least one hour in 2022 could test a possible explanation. The estimated probability of adult decline depends strongly on assumed productivity. The [external predictions](docs/evidence/ckmr-freeze/README.md) are frozen. Management comparisons remain open.

## Start here

- The [evidence guide](docs/evidence/README.md) links the historical sources, independent reviews and [conceptual model](docs/evidence/conceptual-model.md).
- The [verification report](docs/evidence/v0-verification-report.md) describes the annual and monthly individual-based models. The [synthetic study](docs/evidence/v1-synthetic-recovery-report.md) tests which explanations the available surveys can distinguish.
- The [conditional hindcast protocol](docs/evidence/v1-conditional-protocol.md) separates survey prediction, tag evidence, sensitivity tests and the [external prediction lock](docs/evidence/ckmr-preregistration-lock.md).
- [Individual replays](docs/evidence/v1-handoff/README.md) check how to continue a population history. The [oxygen analysis](docs/evidence/v1-oxygen/README.md) tests how monitored depths and stations affect the biological inputs. The [exposure study](docs/evidence/v1-oxygen/sensitivity/README.md) tests those effects by life stage, zone and season. The [timing analysis](docs/evidence/v1-oxygen/sensitivity/timing/README.md) shows which cohorts can influence a mature census.
- The [egg habitat audit](docs/evidence/v1-oxygen/eggs.md) separates recovered cases, wild eggs and captive laying. The [survey design](docs/evidence/v1-survey-design.md) describes the minimum information needed to account for changes in capture conditions.
- The [study plan](docs/plan.md) describes later management, genetic and value-of-information work. General limitations encountered in [OpenPVA](https://github.com/BWBrook/OpenPVA) go in the [engine backlog](docs/openpva-v2.5-backlog.md).

## Reproduce the work

The [baseline guide](docs/evidence/baseline/reproduce.md) uses a separate [OpenPVA 2.4.1 library](https://github.com/BWBrook/OpenPVA/tree/f63610275738d64e7d08b33d2f4a19344a471c97). With that library active, reproduce the demographic, exposure and restart experiments offline.

```sh
Rscript --vanilla scripts/check_baseline.R --full
```

The historical work uses [OpenPVA 2.4.0](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2). Both studies used R 4.6.2. The [historical execution guide](docs/evidence/v1-reproduction.md) covers installation, large experiments and the order of forecast and scoring steps. With the 2.4.0 library active, one offline command checks the historical records and runs 19 analytical tests, including [replacement and density feedback](docs/evidence/replacement.md).

```sh
Rscript --vanilla scripts/check_public_evidence.R
```

Use `--records --git` to compare the 36 recorded files with their original commits in a full checkout, or `--smoke` to add eight small end-to-end runs. The latter requires a C compiler.

The [data dictionary](data/README.md) explains the derived inputs and public source checksums. Model code is in [R/](R/) and drivers in [scripts/](scripts/). Third-party documents, raw workbooks, local material and regenerable bulk outputs stay outside Git.

## Contributors and citation

Barry W. Brook (University of Tasmania) directs the research. Gemini 4 Neon led the original model and data implementation through Phase 3C.1. OpenAI Codex took over implementation for Phase 3C.1b. The [design review](docs/evidence/phase2-cross-lab-review.md) and [V1 review](docs/evidence/phase3c-review.md) document independent contributions and limitations. Barry initiates any manuscript or public policy brief.

See [CITATION.cff](CITATION.cff). Code is available under the [MIT licence](LICENSE). Project text, figures and data are released under [CC BY-SA 4.0](LICENSE-CONTENT). Third-party material retains its own terms.
