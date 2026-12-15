# Reproducing the verification and conditional hindcast

Run from a clean project root. The tracked data are sufficient. [Source reconstruction](../../data/README.md) is optional. All commands below use base or recommended R packages plus OpenPVA. The recorded runs used R 4.6.2 on Linux and the [OpenPVA v2.4.0 release commit](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2). The installed package is separate from the development checkout.

## Environment

Use a separate library, with `renv` available in the normal R installation for the installation command. For a clean checkout with network access the following pins the source. An offline alternative is to pass `renv::install()` a source archive of the same commit.

```sh
mkdir -p local/library
Rscript --vanilla -e 'renv::install("BWBrook/OpenPVA@4ae7f5826da440ee93c8c9100be5cf17fef25bf2", library="local/library", prompt=FALSE)'
export R_LIBS_USER="$PWD/local/library"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

Use a single worker on Windows. The studies use separate deterministic seeds per task. Worker counts in the examples suit a multicore research server. Full recovery, repeated refitting, integration and stress checks can take hours. The tracked compact summaries allow inspection and plotting without those computations.

## Fast checks

```sh
Rscript --vanilla scripts/check_v1.R
Rscript --vanilla scripts/check_v1_protocol.R
Rscript --vanilla scripts/check_v1_external.R
Rscript --vanilla scripts/check_v1_cohorts.R
Rscript --vanilla scripts/run_v1_hindcast.R --synthetic --quick --stage=all
Rscript --vanilla scripts/run_v1_calibration.R --quick
```

The first command checks published source rows, projection accounting and a small synthetic inference example. The second is entirely synthetic. The third tests scores using artificial distributions. The fourth solves the renewal equation separately, derives hatching from cumulative cohort exposure and checks censuses, survival, visits and survey probabilities in 24 histories. The locked model starts both sexes on the female stable age pattern. A supplementary change to sex-specific starting ages changed any demographic target by at most 0.00094% across 18 checks. Quick runs write to separate ignored directories under `outputs/` and cannot substitute for production tables. The hindcast driver also accepts `--synthetic --stage=all` to exercise all full-resolution stages on one synthetic dataset.

## Full tests and synthetic experiments

```sh
Rscript --vanilla scripts/run_v0_verification.R --workers=12
Rscript --vanilla scripts/check_v1_protocol.R --full
Rscript --vanilla scripts/run_v1_diagnostics.R --workers=3
Rscript --vanilla scripts/run_v1_synthetic_recovery.R --workers=12
Rscript --vanilla scripts/run_v1_synthetic_recovery.R --joint --workers=12
Rscript --vanilla scripts/run_v1_ablation.R --workers=6
Rscript --vanilla scripts/run_v1_resolution.R --workers=6
Rscript --vanilla scripts/run_v1_tag_ablation.R --workers=4
Rscript --vanilla scripts/run_v1_power.R --workers=12
Rscript --vanilla scripts/check_v1_replay.R --workers=6
Rscript --vanilla scripts/run_v1_calibration.R --workers=12
Rscript --vanilla scripts/run_v1_calibration.R --controls --workers=10
Rscript --vanilla scripts/assemble_v1_audit.R
Rscript --vanilla scripts/plot_v1_audit.R
```

The V0 suite also regenerates two lifecycle plots. The replay check re-executes one recovery row and one outer bootstrap in every development cell. Table assembly checks the counts, paired comparisons and raw replicate summaries. Use `--core` on the assembly step to reproduce the initial pre-fit evidence packet without the final independently seeded forecast study. The main audit figure reads the committed tables. Hardware timing is excluded from the portable test summary.

## Conditional monitoring analysis

[Read the protocol](v1-conditional-protocol.md) before using the empirical driver. These are separate commands so that the forecast table can be locked before the scoring step. A change in the projection or fitting code, engine fingerprint, core inputs, settings or training records invalidates the saved stage. Keep the same R version and numerical environment throughout. Carry out the commands in sequence.

```sh
Rscript --vanilla scripts/run_v1_hindcast.R --stage=forecast --workers=8
Rscript --vanilla scripts/run_v1_training_targets.R --workers=8
Rscript --vanilla scripts/run_v1_hindcast.R --stage=score --workers=8
Rscript --vanilla scripts/run_v1_hindcast.R --stage=gof --workers=8
Rscript --vanilla scripts/run_v1_hindcast.R --stage=stress --workers=12
Rscript --vanilla scripts/run_v1_hindcast.R --stage=freeze
Rscript --vanilla scripts/check_v1_masses.R
Rscript --vanilla scripts/check_v1_archive.R --export
```

| Stage | What to inspect under `outputs/v1_hindcast/` |
|---|---|
| `forecast` | `input-sha256.csv`, `predictions.csv`, `rebound.csv` and the component, evidence and marginal tables. The two composition series contain probabilities before revealing sample sizes. |
| `training-targets` | `summaries.csv` transforms the sealed training masses without a refit. The committed copy is `v1-forecast/training-targets.csv`. |
| `score` | `assessment.csv` adds observed denominators to produce conditional counts. `scores.csv` compares the three-year block on common outcomes. `branch-scores.csv` includes the corresponding sensitivity comparisons. `modal-length-cdf.csv` uses one highest-weight structural row per component, solely for graphical diagnosis. |
| `gof` | `tests.csv` contains Monte Carlo tail probabilities, binomial uncertainty and the fitted discrepancy terms. `profile-settings.csv` identifies reference-law optima. HM shares the verified H0 test. |
| `stress` | `structural.csv` holds the 22 perturbations for each hypothesis. Its central-calendar, January–April reference differs from the integrated forecast. |
| `freeze` | `predictions.csv` holds 288 target summaries, with an alternative scale table for abundance. `state-probabilities.csv` retains the finite distribution before adding Chao scale uncertainty. Abundance columns are per unit of scale. Weights sum to one within each mapping across all hypotheses. Renormalise within a hypothesis for its own forecast. |

Use `Rscript --vanilla scripts/check_v1_archive.R --forecast` to validate the published forecast on its own. After the external prediction archive is recorded, `Rscript --vanilla scripts/check_v1_archive.R` also checks the scores and recomputes quantiles from the compact state table. Adding `--export` verifies local outputs and copies the compact tables only if no existing frozen table would be changed.

The optional [bulk check](../../scripts/check_v1_masses.R) reindexes all 616,410 rows, sums probabilities by demographic state, checks the 16 biological score decompositions and recomputes the three likelihood terms directly for 99 grid rows. The largest absolute log-mass discrepancy was 3.87 × 10⁻¹³. The [compact check](../../scripts/check_v1_archive.R) also verifies that the prior target distributions before and after scoring agree.

The root RDS files retain intermediate objects and paired draws. The archive digest applies to the specified R build and serialisation. For replication on other platforms compare probabilities and quantiles numerically, allowing for floating point precision. Underlying table semantics and method changes matter more than file bytes. The [scoring contract](ckmr-preregistration-lock.md) is independent of these commands. No stage imports external close-kin estimates.
