# What would it take for each female to replace herself?

*16 December 2026 · Deterministic checks before population projections*

**Changing the maturity schedule alone moves the replacement threshold from 6.69 to 8.42 hatchlings per breeding female per year.** The [historical reference](v1-conditional-protocol.md) at replacement therefore implies a decline under the alternative maturity schedule if we retain the same hatch probability. The two schedules use the same survival rates.

## A threshold that field observations could narrow

Count hatchlings of **both sexes per active female**. Let $Y=EH$ be the product of eggs laid during a breeding year and survival to hatch. For survival from hatch to age $a$ of $l_a$, maturity probability $p_a$, breeding probability $b$ among mature females and female fraction $\pi$, replacement requires

$$
R_0=\pi b Y\sum_a l_a p_a=1.
$$

We hold $b=0.85$ and $\pi=0.5$ fixed. With $E=24$ eggs per active female, the required incubation survival is $H^*=Y^*/24$. Egg output and hatch survival are interchangeable in this calculation. Their separate values matter to a proposed change in one of them. A standing follicle count or the fraction of collected eggs that hatch cannot supply the annual wild yield on its own.

| Maturity and life span assumptions | $Y^*$ | $H^*$ | Annual $\lambda$ at the same $H=0.27858$ |
|---|---:|---:|---:|
| Reference maturity, 13 years | 6.69 | 27.86% | 1.0000 |
| Length-based maturity, 13 years | 8.42 | 35.07% | 0.9719 |
| Reference maturity, 17 years with mortality updated | 5.36 | 22.34% | 1.0285 |
| Length-based maturity, 10 years with mortality updated | 11.78 | 49.10% | 0.9272 |

The [ten schedules](replacement.csv) combine both [maturity curves](../../data/vital-rates.csv) with three age limits. At 10 and 17 years we either move only the limit or also revise the Chen–Yuan component of mortality in the [schedule builder](../../R/parameters.R). The last column of the table above keeps the exact hatch probability that puts the first row at replacement. None of the comparisons rescales juvenile survival to cancel a change. All rates are constant, with benign background survival and no additional fishing, hypoxia or catastrophes. The range reflects the selected assumptions. It has no probability coverage.

## Why a single carrying capacity could decide the answer

In the [central historical example](v1-audit/background.csv), the same 2014 estimate of 3,177 animals represents either all free swimmers or those in the gear-vulnerable size class (approximated by length ≥550 mm). Under the higher productivity schedule the latter implies 19,924 free swimmers. In the linear historical model catchability changes inversely with abundance. Both interpretations give an identical predicted 2025 to 2014 catch-rate ratio of 2.350.

Now use those two sizes **only as fixed inputs to density feedback**. Let $K=10{,}000$ free swimmers of both sexes, the [design value](../../data/parameter-evidence.csv). Exclude eggs. At $H=0.55$, the expected lifetime output before feedback is $R_0=1.97429$ daughters. Multiply each reproductive pulse by the Beverton–Holt factor $D=1/[1+(R_0-1)N/K]$.

| Assumed free swimmers | $N/K$ | Fertility multiplier | Lifetime daughters | Annual $\lambda$ at fixed density |
|---|---:|---:|---:|---:|
| 3,177 | 0.318 | 0.764 | 1.508 | 1.0572 |
| 19,924 | 1.992 | 0.340 | 0.671 | 0.9491 |

The sign switches because the two numbers straddle the assumed capacity. [Ricker feedback](density-scale.csv) gives the same switch. These eigenvalues describe rates held at the indicated density indefinitely. They do not predict an observed year's change in abundance.

Both curves depend on $N/K$. Multiplying $N$ and $K$ by the same factor leaves this response unchanged. In a deterministic model where the per-capita rates depend on abundance only through this ratio, the entire trajectory rescales if we also scale the initial age, sex and egg counts together. Absolute quasi-extinction thresholds, demographic noise and fixed numbers of releases break that equivalence.

**The design range matters.** Holding the 3,177 anchor fixed, the two sizes differ by a factor of 6.27. The assumed $K$ range of 4,500 to 20,000 spans only a factor of 4.44. Thus $N/K$ ranges from 0.159 to 0.706 for all free swimmers and from 0.996 to 4.428 for the gear interpretation. Matching the two ratios would require at least one capacity outside that range. The marginal ranges overlap if we allow different abundance anchors within 1,827–6,247. The calculation holds the central size distribution fixed throughout.

**Next test.** Use matched $N/K$ as a mathematical control. Compare separately with the combinations supported by the absolute abundance and capacity assumptions. Where feedback would have operated in the past, build corresponding histories separately. Switching it on at the January 2026 boundary could manufacture an apparent recovery or decline. The frozen historical analysis remains unchanged.

## Calibrate the affected life stages

Both OpenPVA curves give $D(K)=1/g$ for the argument `growth = g`. When every reproductive pulse is multiplied by the same $D$, lifetime daughters at fixed density are $D R_0$. Choosing $g=R_0$ gives $D(K)=0.50651$ and annual $\lambda=1$. Using low-density annual $\lambda=1.09765$ instead leaves annual $\lambda=1.08340$ at the proposed capacity. This is a prospective calibration check. The historical model contains no such feedback.

A second test distributes the same loss over the first 24 monthly survival transitions after hatching. All future breeders pass through these stages. With the density argument held fixed, the per-month factor is $D^{1/24}$. Both placements give the same replacement point. Changing density through time can give different transients. For feedback affecting only some reproductive paths, solve the full life cycle. Equilibrium alone says nothing about its stability.

If the low-density schedule **already** has $R_0=1$, setting $g=1$ gives no regulation anywhere. Strict suppression at all positive densities would leave it below replacement everywhere. To treat replacement as a realised rate at a reference density, specify the higher low-density productivity and the reference density explicitly.

## Reproduce

Run `Rscript --vanilla scripts/check_replacement.R` with [the pinned OpenPVA library](v1-reproduction.md). The [script](../../scripts/check_replacement.R) checks the cohort calculation and the renewal equation with a seven-month delay against OpenPVA monthly matrices. It checks the stationary age vector at capacity, rebuilds both historical scale mappings, checks rescaling and compares both published tables. Use `--write` to regenerate the tables. There is no Monte Carlo error.
