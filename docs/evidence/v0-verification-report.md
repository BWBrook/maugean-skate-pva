# Verification of the skate models and inference code

*15 December 2026 · Phase 3C.1b · 28 of 28 integration tests passed*

The [test results](v1-audit/verification.csv) give every observation, tolerance and decision. The [executable suite](../../scripts/run_v0_verification.R) runs from committed inputs, without a previous synthetic fit or cached result. [Reproduction instructions](v1-reproduction.md) cover the separate inference, source and scoring checks.

## Engine and clocks

**T01–T03.** The baseline was installed from the [OpenPVA v2.4.0 source commit](https://github.com/BWBrook/OpenPVA/tree/4ae7f5826da440ee93c8c9100be5cf17fef25bf2). T01 checks the version, API, a fingerprint of 280 namespace function definitions, 81 parameters and 28 sex-by-age rows. The annual schedule with every mature female breeding gives $R_0=2.32270$ and $\lambda=1.13512$. With breeding probability 0.85 the corresponding values are 1.97429 and 1.10685. The reconstructed Grant matrix gives 1.27444 and 1.02797. The alternative collapsed schedule gives 1.86549 and 1.09857. The latter is a change to the life-cycle convention.

**T04–T05.** Compare the same November boundaries in years 2–10 for all clocks. Each mean uses 512 independent runs per implementation. The annual-minus-zero-delay interval now lies entirely inside ±0.002 per year. The [earlier 80-run check](https://github.com/BWBrook/maugean-skate-pva/blob/b7c649e/docs/evidence/v0-verification-report.md) was insufficient to demonstrate this. The seven-month delay has a distinct renewal target, so the equality test applies only to the zero-delay implementation.

| Clock | Mean log growth per year | MCSE | 95% Monte Carlo interval |
|---|---:|---:|---:|
| Annual | 0.101761 | 0.000344 | 0.101086–0.102437 |
| Monthly, no delay | 0.101156 | 0.000300 | 0.100566–0.101745 |
| Monthly, seven months | 0.092704 | 0.000300 | 0.092114–0.093293 |
| Annual minus monthly, no delay | +0.000606 | 0.000456 | −0.000290 to +0.001502 |

[Clock statistics](v1-audit/clocks.csv) use a Welch interval for the difference. The targets are 0.10152 and 0.09317. Mean annual departure is 0.10 with zone departures 0.0756, 0.1261 and 0.1345. The monthly and half-year matrices reproduce the annual operator. The simulated zone proportions were 0.549/0.251/0.200 annually and 0.550/0.249/0.201 monthly.

## Demography and bookkeeping

**T06–T08.** Three recruitment settings have matched expected female age-four recruits $C=0.94273$ per mature female and the same growth eigenvalue. They give different responses to targeted improvements. For 100 mature females, breeding probability 0.85 and 40 age-one releases surviving their transition with probability 0.70, the break-even change in hatch probability is

$$\Delta H^* = \frac{40 \times 0.70}{100 \times 0.85 \times E \times S_0}.$$

The simulation starts 142 age-eight females, giving 99.77 expected mature survivors and 84.81 active breeders. Values below are gains in age-four females following a 1.8 pp change in hatch success or releases. Monte Carlo SEs use 1,500 paired replicates.

| Regime | Break-even | Expected gain, eggs / releases | Simulated eggs ± MCSE | Simulated releases ± MCSE |
|---|---:|---:|---:|---:|
| Reference, 24 eggs | 2.285 pp | 3.085 / 3.916 | 2.98 ± 0.26 | 3.92 ± 0.05 |
| 45 eggs, loss spread over ages 0–3 | 1.458 pp | 3.085 / 2.500 | 3.12 ± 0.27 | 2.51 ± 0.04 |
| 45 eggs, additional loss at age 0 | 2.285 pp | 3.085 / 3.916 | 3.00 ± 0.26 | 3.98 ± 0.05 |
| C, loss spread over ages 0–3 | 1.121 pp | 3.771 / 2.349 | 3.99 ± 0.30 | 2.35 ± 0.04 |
| C, additional loss at age 0 | 1.869 pp | 3.771 / 3.916 | 3.49 ± 0.29 | 3.91 ± 0.05 |

In the last case the analytical difference favouring releases is 0.145. The simulated egg-minus-release difference of −0.42 ± 0.29 is unresolved. T08 checks competing risks against fixed 348-day examples. The [dated event model](v1-historical-data.md) in V1 uses the individual histories.

**T09–T16.** No capsule hatches before seven months. Removing all dams leaves mean hatching consistent with the independent ledger (6,419.3 intact and 6,409.1 with removal). Every accounting residual is zero. Bathurst remains empty, observation settings leave the latent census unchanged, and serial and parallel runs agree at fixed seed. Parameter overrides propagate before schedule and movement construction. Simulated loss of 200 initial capsules is detected. Common environmental tapes preserve their prefixes across extra steps and replicates.

An alternative native egg stage retains maternal identifiers and reconciles native accounting. Its monthly life table reproduces both annualised eigenvalues within $10^{-11}$. With 30 ten-year runs the native version gave log growth 0.09375 ± 0.00097 MCSE and a peak of 13,579 living agents, versus 8,658 for the separate capsule ledger. The [engine backlog](../openpva-v2.5-backlog.md) distinguishes ergonomics and scaling from missing functionality.

## Environmental coupling

**T17–T22.** All 110 physics checks passed. The maximum compartment closure error in the lower oxygen-demand stress test was $7.4\times10^{-13}$ t. The reservoir window withheld and returned $4.41\times10^8$ m³, with zero volume error at reported precision. The intervention uses only information available to that step. The structural fraction $0.70\eta w/(1+0.25\eta)$ is 0.15474 at the defaults and at most 0.448 within the stated ranges. This is a basin-wide flux ratio when injection equals demand. The [spatial check](v1-oxygen/README.md) covers unequal demand and local plume weights. The original test leaves those cases open.

T19 uses just six paired three-year runs to verify that oxygen and flow affect demography. The mean reference endpoint was 3,221.33. A2, A4 and A6 changed it by +149.17 ± 49.52, +271.17 ± 83.46 and +227.00 ± 110.33 MCSE. A6 minus A4 was −44.17 ± 136.37. These are implementation checks. They cannot rank policies. T18 and T21 guard the historical inputs and held-out targets. T20 checks schedule changes, depth shares, releases and tape generation.

## Environmental and statistical checks

- **T23–T24** verify direct sonde coverage, distinguish the same-day WHA oxygen difference (−4.675 mg/L) from the monthly difference (−4.775 mg/L), and check tag follow-up, hatch overrides, depth allocation and length selectivity.
- **T25** gives hatch probability 0.4082 under the August 2022–February 2023 sequence at WHA mid-depth, compared with 0.5360 using seasonal medians. The benign V1 annualised eigenvalue agrees with the delayed monthly table within $2.6\times10^{-7}$.
- **T26–T28** run projection, likelihood and refit checks directly. The maximum discrepancy from a single-row projection is $2.8\times10^{-14}$ and the log evidence error is $2\times10^{-13}$. The inputs reconcile six sex totals, eight early and three later deaths, 4,620 surviving animal-days and three empty CKMR targets. Across 254 forced months, the capsule ledger residual is at most $2.2\times10^{-16}$ per initial free swimmer. The marked mature cohort excludes new entrants from survival.
- The [additional inference checks](../../scripts/check_v1_protocol.R) compare the accelerated and exhaustive searches, test global nuisance integration, halve the random-walk grid spacing, corrupt the held block, replay with a second worker count and verify trend and survival targets. See the [synthetic study](v1-synthetic-recovery-report.md) for how much the observations can distinguish.

## Life cycles

![Annual benchmark lifecycle](../figures/lifecycle-annual.png)

![Monthly capsule lifecycle](../figures/lifecycle-seasonal.png)
