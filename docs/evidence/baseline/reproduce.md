# Reproducing the demographic baseline

[Results](README.md) · [Calculations](methods.md) · [Review brief](review.md)

Run from the project root, or the `skate/` directory of the review ZIP. Base and recommended R packages plus OpenPVA suffice. The recorded environment was R 4.6.2 on Linux with one numerical library thread and up to two workers. The experiments use the public files locally. No outcome download, new catch fit or external comparison is part of this workflow.

## Records alone

```sh
Rscript --vanilla scripts/check_baseline.R --records
```

This compares the 28 literal file paths in the [earlier input list](../v1-forecast/input-sha256.csv) and the 56 entries in the [baseline manifest](manifest.csv) with their SHA-256 digests. The latter cover source, designs, supplementary inputs and 21 output tables. The two additional historical identifiers refer to a training object and the old engine fingerprint. This run reads neither a training object nor any forecast outcome. The manifest documents the files *after* the work. It cannot establish prospective choice of methods.

## Two libraries

The [historical work](../v1-reproduction.md) uses [OpenPVA 2.4.0](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2). The new runs use [2.4.1](https://github.com/BWBrook/OpenPVA/tree/f63610275738d64e7d08b33d2f4a19344a471c97). Select the appropriate library before starting R. If installation is necessary, a connected machine with `renv` can prepare both from the pinned sources.

```sh
mkdir -p local/lib240 local/lib241
Rscript --vanilla -e 'renv::install("BWBrook/OpenPVA@4ae7f5826da440ee93c8c9100be5cf17fef25bf2", library="local/lib240", prompt=FALSE)'
Rscript --vanilla -e 'renv::install("BWBrook/OpenPVA@f63610275738d64e7d08b33d2f4a19344a471c97", library="local/lib241", prompt=FALSE)'
```

For an offline installation, substitute a local package source tarball exported at the corresponding commit. We installed 2.4.1 this way. On R 4.6.2 the [engine check](../../../scripts/check_baseline_engine.R) also compares hashes of deparsed function names, signatures and bodies (280 functions on 2.4.0 and 285 on 2.4.1). R versions can change the text representation of functions.

## Numerical comparison

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
R_LIBS_USER="$PWD/local/lib240" Rscript --vanilla scripts/check_baseline_engine.R
export R_LIBS_USER="$PWD/local/lib241"
Rscript --vanilla scripts/check_baseline.R
Rscript --vanilla scripts/check_baseline.R --full
```

The first command using 2.4.0 independently checks the [reference hashes](engine.csv). It is optional if the original library is unavailable. The [driver](../../../scripts/check_baseline.R) starts clean R sessions with the selected 2.4.1 library.

- The default verifies every recorded file. It recalculates the engine checks, adversarial tests, equilibrium and recovery, oxygen scores, dated restart, simulation summaries, analytical discrepancy check and regulated individual tests. It reruns the first seed of each recorded batch. Remaining individual values come from the supplied tables.
- `--full` also repeats all 768 individual draws, the 1,024 follow-up draws, timing perturbations, size tests, next-generation calculations, midpoint searches, permutations and regulated trajectories. This mode compares values without rewriting the tables. The numerical tolerance is $10^{-8}\max(1,|x|)$ by default, $10^{-7}$ for the numerical stability derivatives and $10^{-10}$ for the calendar table. The integer draw records must agree exactly. Raw engine plots from the axis tests go under `outputs/`.
- `--regenerate` writes the 20 new numerical tables and seven plots. It checks the table bytes against the existing manifest, including the 2.4.0 reference table. Floating-point output can vary across builds. Use a disposable copy for this mode. As an additional check, rebuild `engine.csv` first with `R_LIBS_USER="$PWD/local/lib240" Rscript --vanilla scripts/check_baseline_engine.R --write`. No 2.4.1 run may regenerate the old reference. Rebuilding the manifest is a separate developer operation and has no place in a reproduction check.

In a clean copy we omitted the original 21 numerical tables and seven plots, rebuilt `engine.csv` under 2.4.0, then ran `--regenerate` under 2.4.1. All 21 CSVs and seven PNGs matched byte for byte. The 2.4.1 rebuild took about four minutes on the test system. Plot bytes may differ with fonts and graphics libraries. An initial process stopped during the individual replays with a termination signal and no R diagnostic. The complete rerun used fresh files and unchanged simulation seeds.

## Source and output map

| Driver | Records |
|---|---|
| [Engine](../../../scripts/check_baseline_engine.R) | [Biological hashes](engine.csv), [clock](../../figures/baseline-clock.png), [annual](../../figures/baseline-lifecycle-annual.png), [separate capsules](../../figures/baseline-lifecycle-monthly.png), [individual eggs](../../figures/baseline-lifecycle-native.png) |
| [Failure tests](../../../scripts/check_baseline_contracts.R) | Assertions for invalid inputs, calendar alignment, withheld observations, fixed depth, birthdays and movement |
| [Regulation](../../../scripts/run_baseline_regulation.R) and [timing](../../../scripts/check_baseline_timing.R) | [Equilibria](equilibria.csv), [recovery](recovery.csv), [annual paths](recovery-annual.csv), [duration changes](duration-stability.csv) |
| [Absolute scale](../../../scripts/run_baseline_scale.R) | [Relative controls](scale-control.csv), [size translations](size.csv) |
| [Oxygen](../../../scripts/run_baseline_oxygen.R) | [Individual folds](oxygen-folds.csv), [scores](oxygen-scores.csv) |
| [Restart](../../../scripts/run_baseline_restart.R) | [Calendar](calendar.csv), [individual draws](individuals.csv), [comparisons](individual-checks.csv) |
| [Follow-up draws](../../../scripts/check_baseline_discrepancy.R) and [regulated individuals](../../../scripts/check_baseline_individual.R) | [Independent draws](extra-draws.csv), [moments](extra-checks.csv), [feedback](individual-feedback.csv) |
| [Renewal](../../../scripts/run_baseline_renewal.R) and [duration mixtures](../../../scripts/run_baseline_midpoints.R) | [Thresholds](renewal.csv), [duration sensitivity](duration-exposure.csv), [midpoints](midpoints.csv) |
| [Oxygen order](../../../scripts/run_baseline_order.R) | [Permutation pairs](permutations.csv), [ordering and averaging](order.csv) |
| [Combined stress](../../../scripts/run_baseline_stress.R) | [Dynamic trajectories](regulated-stress.csv) |
| [Plotting](../../../scripts/plot_baseline.R) | [Recovery](../../figures/baseline-recovery.png), [exposure](../../figures/baseline-oxygen.png), [stress](../../figures/baseline-stress.png) |

Join `id` in the shock, scale, stability and stress tables to `equilibria.csv`. The original shocks differ in whether they halve deposited eggs. The scale and environmental stress experiments scale all cohorts. Free-swimmer, egg and mature fractions are each relative to their own benign equilibrium in the recovery and stress tables. `depletion` in the size experiment means $N/K$. In the oxygen results, `direct` denotes 2012–23, `common` the 2014–23 subset and `matched` the six stations in 2014–23. `rho_year` is a local annualised modulus. `rho` in the renewal table is a next-generation reproduction number.

## Review copies and legacy checks

In a full Git checkout, `Rscript --vanilla scripts/package_baseline_review.R` builds a [review ZIP and reading copy](../../../scripts/package_baseline_review.R) under `outputs/baseline/review/` using a specified list of committed paths. The ZIP contains the baseline code, input dependencies, seven figures and numerical records. Start with `docs/evidence/baseline/review.md`. Some background reading linked in these notes resides only in the full repository. The reading copy contains selected sources and tables for a reviewer who cannot execute code. It is separate from the reproducible ZIP.

Only in the full repository, with 2.4.0 active, `Rscript --vanilla scripts/check_public_evidence.R --records --git` checks the 36 earlier records against their original Git objects. The [historical suite](../v1-reproduction.md) with `--smoke` passed all 19 analytical checks and eight small runs. The scoring software test uses artificial data. The 28-test historical prototype suite was not repeated in this phase.
