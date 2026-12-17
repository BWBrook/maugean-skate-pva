# Reproducing the verification and conditional hindcast

For the subsequent demographic and environmental stress tests use the [baseline guide](baseline/reproduce.md) and its separate OpenPVA 2.4.1 library.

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

## One-command public check

The [evidence checker](../../scripts/check_public_evidence.R) verifies 28 numerical tables and eight design documents against the [checksum list](v1-record-sha256.csv). It then runs 19 independent R sessions covering the historical code, held survey scores, synthetic and post-fit summaries, external scoring on artificial data, deployment checks, individual transfer, oxygen tests and [replacement under density feedback](replacement.md). No files are downloaded.

```sh
Rscript --vanilla scripts/check_public_evidence.R
```

- `--records` checks only the bytes in the listed files using base R 4.6.2. Preserve original line endings when checking out the repository.
- `--git` also compares each digest with the blob at the listed commit. This option needs Git history. Use `--records --git` for a quick provenance check in a clone.
- `--smoke` adds eight short runs, including the compiled rank calculation. These require a C compiler and write to ignored working directories. They exercise the pipeline without reproducing the large simulations.

The checksum list was created after the experiments. The table records point to the first deposit in the forecast, training or scoring commit. The eight designs are the pre-fit V1 protocol, the amended plan for the independent replication, the individual replay, the station substitutions, the exposure perturbations, the depth-weight comparison, the timing study and the corrected net-duration analysis design. Hashes can establish agreement with those files. They cannot establish who had seen the data. The dated [comparison record](ckmr-preregistration-lock.md) describes exposure and chronology. Leave the design documents and forecasts intact when appending later work.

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

## Review checks with only the public tables

These three commands require only base and recommended R packages. They do not alter the published tables.

```sh
Rscript --vanilla scripts/check_v1_review.R
Rscript --vanilla scripts/check_v1_deployments.R
Rscript --vanilla scripts/summarise_v1_rank_check.R
```

The first independently checks the decompositions, endpoint evidence, scores, composition bounds and post-lock sensitivities. The second exercises synthetic deployment fixtures and the reported margins. The third checks every replicated rank and its interval flag. `Rscript --vanilla scripts/plot_v1_hindcast.R` redraws the three [technical assessment](v1-hindcast-report.md) figures from small tables on a system with Cairo graphics.

## Reproducing the post-lock sensitivity studies

The [study plan](v1-review-experiments.md) describes these additions. Run after the six-survey fit. Length and filter diagnostics require the compatible `score.rds`. Only the graded and common-event fits require a new full integration. The filtered analysis recalculates size probabilities for each row while keeping count and tag terms fixed.

```sh
Rscript --vanilla scripts/run_v1_review.R --workers=12
Rscript --vanilla scripts/summarise_v1_review.R --graded-only
Rscript --vanilla scripts/run_v1_review.R --event --workers=12
Rscript --vanilla scripts/summarise_v1_review.R
Rscript --vanilla scripts/check_v1_lengths.R --workers=4
Rscript --vanilla scripts/diagnose_v1_results.R
Rscript --vanilla scripts/check_v1_filtered.R --workers=5
```

The first summary checks the predetermined refinement criterion. It writes to `outputs/v1_review_preview/`. This study did not trigger the 33-level extension. The second summary and the diagnostic script write the derived [review tables](v1-diagnostics/README.md). The length step must precede the diagnostic step to regenerate both sets of size expectations. Compare the two CSVs under `outputs/v1_filtered/` with the files of the same names under `docs/evidence/v1-diagnostics/`. The option `--allocations` exercises the pooled arithmetic alone. The pooled size totals were never supplied to the forecast run.

## Independent simulation replication

The optional batched calculation needs the C compiler and headers for `R CMD SHLIB`. The build is confined to a temporary directory. The original R fits require no such extension. A quick synthetic check uses three histories and a reduced design. The full jobs use the [fixed 1,000 seeds](v1-review-experiments.md#independent-calibration-replication-specified-after-the-first-800-histories), with two time partitions for every history. Limit worker count to available physical memory. The 25-worker command targets a research server.

```sh
Rscript --vanilla scripts/run_v1_rank_check.R --quick
Rscript --vanilla scripts/run_v1_rank_check.R --replay
Rscript --vanilla scripts/run_v1_rank_check.R --workers=25
Rscript --vanilla scripts/summarise_v1_rank_check.R --export
Rscript --vanilla scripts/check_v1_rank_rows.R --workers=12
```

The replay uses four rows of the earlier synthetic experiment. The summary with `--export` checks the raw results against the compact files and refuses to overwrite differences. Without that option it uses only the Git files. The last command reads the compact replication and reconstructs the same five extreme histories through the original R code. Inspect `outputs/rank_direct/check.csv` against [the reference errors](v1-audit/rank-direct.csv). Floating point differences can vary by platform. The tolerance is $10^{-8}$. These jobs read no empirical survey responses or external outcomes.

## Population and egg transfer

The [handoff design](v1-handoff-design.md) and [results](v1-handoff/README.md) are independent of the forecast and score pipeline. The first command needs only base R and the public tables. The next three are small integration checks with the pinned OpenPVA installation.

```sh
Rscript --vanilla scripts/summarise_v1_handoff.R
Rscript --vanilla scripts/check_v1_handoff.R
Rscript --vanilla scripts/run_v1_handoff.R --quick --workers=2
Rscript --vanilla scripts/run_v1_restart.R --quick
```

To reproduce all individual censuses and both abundance mappings from the tracked inputs, run the following. Omit the worker argument for a serial run. The two drivers write under `outputs/`. The export option verifies existing public files and creates missing ones.

```sh
Rscript --vanilla scripts/run_v1_handoff.R --workers=16
Rscript --vanilla scripts/run_v1_restart.R --workers=8
Rscript --vanilla scripts/summarise_v1_handoff.R --export
```

## Oxygen sampling and physical checks

Run the [oxygen checks](v1-oxygen/README.md) and regenerate the figure with the tracked tables. The test reads the matched profiles, runs the four synthetic structures, solves the equilibrium cases and recalculates the statistics. Adding `--export` to these two checks overwrites the six initial derived CSVs and the physical scope table respectively.

```sh
Rscript --vanilla scripts/check_v1_oxygen.R
Rscript --vanilla scripts/check_v1_physical_scope.R
Rscript --vanilla scripts/plot_v1_oxygen.R
```

For a separate check against the original August 2024 sonde workbook, place the [manifest version](../../data/source-manifest.csv) in `data-raw/epa/` as described in the [data guide](../../data/README.md). The command verifies the workbook and reconstructs the matched site aggregates. Use `--export` to create missing matched and sampling tables. Existing tables must agree byte for byte. Individual readings and the workbook stay outside Git.

```sh
uv run --script scripts/match_v1_profiles.py
```

## Population sensitivity to the station set

The [population check](v1-oxygen/population.md) runs without the original workbooks. These commands read the public tables, check the calculations and generate the figure. The two smoke runs use small subsets. When using Windows, set `--workers=1`.

```sh
Rscript --vanilla scripts/summarise_v1_oxygen_population.R
Rscript --vanilla scripts/plot_v1_oxygen_population.R
Rscript --vanilla scripts/run_v1_oxygen_population.R --quick --workers=2
Rscript --vanilla scripts/run_v1_zone_diagnostic.R --quick --workers=2
```

For the full deterministic experiment and the subsequent exploratory zone comparison, use the following. The second command independently uses the original projection to check both endpoints against the public `population.csv`. If recreating that table in a fresh directory, first copy `outputs/v1_oxygen/population.csv` to `docs/evidence/v1-oxygen/`. The last step checks all three files against the public versions, creating missing tables.

```sh
Rscript --vanilla scripts/run_v1_oxygen_population.R --workers=18
Rscript --vanilla scripts/run_v1_zone_diagnostic.R --workers=8
Rscript --vanilla scripts/summarise_v1_oxygen_population.R --export
```

## Exposure by zone, season and layer

The [exposure test](v1-oxygen/sensitivity/README.md) uses the [station aggregates](v1-oxygen/sampling-support.csv) as well as the paired depth profiles. The verification recalculates all summaries directly from the four compact endpoint matrices. It does not require the private working directories.

```sh
Rscript --vanilla scripts/check_v1_exposure.R
Rscript --vanilla scripts/run_v1_depth_weights.R --check
Rscript --vanilla scripts/plot_v1_exposure.R
Rscript --vanilla scripts/run_v1_exposure.R --quick --workers=2
```

To repeat the 82,080 deterministic projections, use the following. The driver also verifies the earlier three backgrounds, calendar alignment, independent serial repeats, null responses and the sign of the imposed changes. The export reads `outputs/v1_exposure/`. It only creates missing public files and checks any that already exist.

```sh
Rscript --vanilla scripts/run_v1_exposure.R --workers=24
Rscript --vanilla scripts/check_v1_exposure.R --export
```

The [exploratory control](v1-oxygen/sensitivity/depth-design.md) compares the warm and cool seasons under reversed, equal and reference depth weights. The `--check` above recalculates the comparison and replays 54 of the 3,510 endpoints. The following commands run the smaller test and the full experiment. Both check the corresponding rows of the published [depth counts](v1-oxygen/sensitivity/depth-counts.csv) and [seasonal responses](v1-oxygen/sensitivity/depth-seasons.csv). The full run writes to `outputs/v1_depth/`. Floating-point results were generated on Linux with single-threaded BLAS.

```sh
Rscript --vanilla scripts/run_v1_depth_weights.R --quick --workers=2
Rscript --vanilla scripts/run_v1_depth_weights.R --workers=12
```

## Egg collection and effort by depth

The [evidence check](v1-oxygen/eggs.md) uses only the tracked CSVs. The second command is optional. It requires the [manifest version](../../data/source-manifest.csv) of the 2020 Moreno et al. FRDC report in `data-raw/epa/` and Poppler's `pdfimages`. The chart reads must agree with the tracked tables, including the differences from the published text. Use `--export` to create missing tables. It will never overwrite an existing digitisation.

```sh
Rscript --vanilla scripts/check_v1_egg_evidence.R
uv run --script scripts/digitise_moreno_eggs.py
```

## Timing of the mature response

The [timing study](v1-oxygen/sensitivity/timing/README.md) covers the juvenile calendar controls, allocation of newly laid eggs and contributions of each year. The first two commands use only the public tables and code. The third runs a 90-pair subset. The checker compares 20,376 endpoints against the two earlier studies and tests the contributions independently with a dated-cohort calculation.

```sh
Rscript --vanilla scripts/check_v1_timing.R
Rscript --vanilla scripts/plot_v1_timing.R
Rscript --vanilla scripts/run_v1_timing.R --quick --workers=2
```

The full computation uses the original and matched oxygen profiles and the public reference endpoints from the earlier experiments. The driver verifies serial repeats and writes to `outputs/v1_timing/`. The export option tests all 30,564 pairs, compares against the existing public tables and creates any missing tables. The reported full runs used 24 and 16 workers.

```sh
Rscript --vanilla scripts/run_v1_timing.R --workers=24
Rscript --vanilla scripts/check_v1_timing.R --export
```

## Net duration and effort

The [duration analysis](v1-effort/README.md) and [deployment checks](v1-survey-design.md) use tracked margins and synthetic fixtures. Both run without any original deployment files. The checks test the bounds on duration-adjusted effort, verify finite allocations, enumerate response curves, compare the analytical threshold with a numerical search and check the effect of a single exceptional duration.

```sh
Rscript --vanilla scripts/check_v1_deployments.R
Rscript --vanilla scripts/check_v1_duration.R
Rscript --vanilla scripts/plot_v1_duration.R
```

Use `--export` with the duration check to recreate any missing summary tables. Existing tables must agree. The [first design](https://github.com/BWBrook/maugean-skate-pva/commit/10f52c65d9aa49615f0b25501b7d1690feca8b7c) reversed the roles of the two years in one sentence. The recorded [correction](v1-effort-design.md) precedes calculation of all pairs. The additional positive minima, sufficient counts and calculations using known durations followed the first set of bounds.
