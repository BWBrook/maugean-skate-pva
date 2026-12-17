# Baseline calculations and checks

[Results](README.md) · [Reproduction](reproduce.md) · [Review brief](review.md)

The [design](design.md) preceded the main runs. The [follow-up](followup.md) records checks motivated by the first results, including the timing perturbation and extra simulation batches. The [controls](controls.md) separate scale from depletion and order from averaging. The fixed-density explanation below was derived after inspecting the dynamic runs. All counts in deterministic trajectories are expectations. A fractional animal is meaningful on that scale.

## Calendar and state

A state dated 1 January precedes the month's events. The [monthly update](../../../R/baseline_projection.R) takes the number of free swimmers of both sexes before any deaths. Animals survive in their original zone, move, age and, on birthdays, can become mature. Hatching follows incubation. Females that have just reached an eligible birthday can then lay. Eggs laid at the end of January face their first exposure in February and their seventh in August. They first appear as free swimmers in the 1 September state. The oldest birthday is included, with zero survival to the next census.

Each of three zones carries age in months from 0 to $12a_{\max}$ for each sex, mature and marked subsets, and separate egg cohorts at two depths. The [monthly life table](../../../R/parameters.R) uses the [age-specific schedules](../../../data/vital-rates.csv) and [parameter evidence](../../../data/parameter-evidence.csv). The probability of maturing conditional on still being immature is $(p_a-p_{a-1})/(1-p_{a-1})$ for cumulative maturity $p_a$, with no transition needed once all are mature. Maturity has no effect on movement or survival here. There is no mate limitation. The maturity fraction within an age and sex therefore suffices in the pooled equilibrium experiments. Age, sex and maturity are explicitly carried during the historical restart.

At each update, survivors plus hatches must equal the next free-swimmer stock. Initial incubating eggs plus new eggs minus hatches and losses must equal the next egg stock. Marked numbers cannot increase. The [failure tests](../../../scripts/check_baseline_contracts.R) reject shifted dates, gaps, invalid probability multipliers, duplicated layers, incomplete cohorts and rearranged zone labels. Separate tests start with eggs alone and follow an animal across age four under forced movement between zones of unequal risk.

## Regulation and equilibrium

The [equilibrium code](../../../R/baseline_regulation.R) starts with the ten [previously checked schedules](../replacement.csv). Age limits 10 and 17 include a second choice updating mortality with longevity. In the 13-year cases we additionally change benign survival to hatch $H$ from 0.55 to $0.55/\sqrt{R_{\rm op}}$ or $0.55/R_{\rm op}$, where $R_{\rm op}$ is the lifetime output of that maturity schedule at 0.55. This gives the geometric midpoint or replacement. Each setting retains its own benign low-density reproduction number $R_0$. The reference $R_0$ is 1.9743 and its low-density annual growth factor is 1.09765.

Let $q=N/K$ with $K$ measured in free swimmers. Eggs have their own inventory. The OpenPVA multipliers use `growth = R0`, giving

$$
D_{\rm BH}(q)=[1+(R_0-1)q]^{-1},\qquad
D_{\rm Ricker}(q)=R_0^{-q}.
$$

We either multiply egg output by $D$ or multiply monthly survival before age 24 months by $D^{1/24}$. Every reproductive path goes through those 24 months. Both placements give lifetime output one at a fixed $q=1$. If $R_0=1$ the model is neutral and has no attracting capacity. In the dynamic runs $D$ is recomputed each month. Juveniles consequently experience the geometric mean of the multipliers along their own first two years.

To construct equilibrium, start one hatchling per month split by sex, multiply through monthly survival including the chosen feedback, and set the egg mass at elapsed month $j$ to $H^{j/7}/H$, for $j=0,\ldots,6$. Scale all stocks to $K$ free swimmers. The [driver](../../../scripts/run_baseline_regulation.R) checks every cell after one month and reports [50 initial states](equilibria.csv). For each shock, [annual counts](recovery-annual.csv) are fractions of the same stock before removal. [Recovery times](recovery.csv) use annual censuses through year 27. An `NA` means the criterion was still unmet at the horizon. An entry of 27 has no later years in which to test persistence. The minima use monthly censuses.

### Stability and timing

At equilibrium the Jacobian is the fixed-rate projection plus the derivative of density feedback. For each affected output cell $i$, subtract $x_i e/K$ from every free-swimmer column, where $e=-d\log D/d\log N$ at capacity. For nursery survival divide this adjustment by 24. The egg-output row receives no such adjustment under nursery feedback because breeders are older. We checked directional derivatives in the [analytic calculation](../../../R/baseline_regulation.R) and each column by central differences in a [second implementation](../../../scripts/check_baseline_timing.R).

The annualised dominant modulus is $|\lambda_{\rm month}|^{12}$ for this local perturbation. It differs from the low-density growth factor. The two calculations agree to within $4\times10^{-12}$ in the fixed-duration cases. The 10-year cap-only, reference-maturity Ricker fertility case has a complex pair with annual modulus **1.000155** and a period of **2.39 months**. This concerns local stability of the pooled deterministic equilibrium. It is insufficient evidence for population cycles in nature.

In the [timing checks](duration-stability.csv), splitting 0.5% of each new cohort into six months of incubation and 0.5% into eight brings all 48 regulated moduli below one. The wider 12.5%, 75%, 12.5% mixture changes the year-27 free-swimmer and mature-female percentages after the fish-only shock by at most 0.031 and 0.0032 percentage points respectively. The model preserves mean duration and cumulative benign survival. It omits correlation between temperature, development and survival.

### Absolute size and relative density

The [size experiment](../../../scripts/run_baseline_scale.R) uses the 13-year reference case. The [72 controls](scale-control.csv) cross three capacities (4,500, 10,000, 20,000), three starting fractions (0.5, 1, 2), four feedback choices and an on/off switch. Removing feedback throughout this test exposes the operational low-density rates, unlike the benign replacement control. Changing all stocks and capacity together changed monthly counts divided by $K$ by less than $2\times10^{-14}$. Fixed additions, absolute thresholds or demographic variation can break that invariance.

For the [144 scale examples](size.csv), scale each equilibrium to one of three counts (1,827, 3,177, 6,247) of either all free swimmers or those with modelled total length at least 500, 550 or 600 mm. Cross with the three capacities and four feedback choices. Hold this starting composition fixed as a proportion of the initial population. Subsequent feedback changes as abundance changes. The field count and the capacity range remain assumptions about different quantities.

The youngest selected animals at the lowest length cut are 35 months old. With survival from hatch $l_{s,a}$ at monthly age $a$ and sex fractions $\pi_s$, the ratio of mature females to selected animals at equilibrium is

$$
\frac{\pi_F\sum_a l_{F,a}p_{F,a}}
     {\sum_s\pi_s\sum_a l_{s,a}\,\mathbf{1}(L_{s,a}\ge c)} .
$$

Every nonzero term has passed through the complete nursery stage. Its common penalty cancels in this ratio. We checked it against the background survival schedule separately at every cut. A nonstationary cohort distribution, length scatter, different gear selectivity or sex-specific competition could change the result. The archived [2014 illustration](../density-scale.csv) uses its own age composition and survey calendar.

## The January boundary

The [restart driver](../../../scripts/run_baseline_restart.R) calls the [historical state builder](../../../R/v1_handoff.R) with unweighted reference settings. Suffix 0 denotes operational productivity, 1 benign replacement. H0 has no additional biological response. HE adds oxygen effects on eggs, HJ on juveniles, HA an acute older-animal loss and HM oxygen-dependent movement. HX combines HE with HA. HQ has the H0 population. The HX pulse factor is one. HA and HX use January–April 2019 only. These hypotheses are distinct from the combined egg and juvenile sensitivity in the periodic experiment.

- The [continuous calculation](../../../R/baseline_restart.R) starts on 1 November 2018. It compares 86 monthly steps per history against the earlier implementation, including maturity, marks, both egg depths, laying, losses and hatches, plus the November 2018–24 start censuses. The largest [recorded discrepancy](calendar.csv) was below $2\times10^{-15}$ in normalised units. The split and uninterrupted continuations agreed exactly. The January reconstruction also reproduced the seven hatches supplied by previously laid eggs.
- For January–December 2026 we assigned the January–December 2012 profiles, 0.2% annual residual fishing and no new acute event. The November census is after ten steps. This is a test calendar only. The [late historical inputs](../v1-handoff/README.md#limits-of-the-transfer) include converted profiles. We did not change the November origin of the original seasonal prototype.
- A separate 14-step individual run starts on 1 November 2025. Immediately before January it serialises state, cursor, date and random stream, clears the state and resets the generator. Restoring the checkpoint reproduced each interval, all individuals, every egg and the final random stream exactly in all 12 cases. The compiled process list and forcing are common to both executions. The test concerns an in-memory restart in the same software environment.
- In a fresh sample from the January expected grid, separate random offsets systematically round animals and eggs. Exactly 800 free swimmers start each run. The initial mature group is marked. The [768 trials](individuals.csv) reconciled 9,216 intervals for animals and eggs, with no Bathurst entries. The first trial of each case was independently run serially. The [432 comparisons](individual-checks.csv) cover nine correlated metrics at months 1, 7, 10 and 12. The SE of each simulated mean is the sample SD across 64 runs divided by eight.

### A discrepancy worth retaining

The largest difference was **−4.31 estimated Monte Carlo SE** for mature animals at month seven in high-productivity HX, close to the 4.5 investigation rule. For the same month and replacement HX, the WHA count differed by −3.23 SE. We retained both results and [investigated](../../../scripts/check_baseline_discrepancy.R).

At seven months no hatchling can yet be mature. For each initial age, sex and maturity cell compute the chance $p_i$ of surviving and being mature, including birthday transitions. Conditional variance is a sum of Bernoulli variances. Averaging over integer counts gives $\sum_i n_i p_i(1-p_i)$ for expected counts $n_i$. Add the variance of conditional means across the intervals between systematic-rounding breakpoints. In the first HX case these contributions are 21.4473 and 0.5035 animals squared. The exact mean is 77.5704 and the original mean 75.1406, a discrepancy of −4.15 model-based SE.

In [512 further draws per background](extra-draws.csv) with disjoint seeds, the [means](extra-checks.csv) were 77.660 ± 0.201 and 115.410 ± 0.252 Monte Carlo SE against 77.570 and 115.084. The second WHA count was 147.080 ± 0.400 against 146.489. The extra batches give no evidence of a persistent discrepancy of the original size. They do not eliminate the original result or constitute independent ecological validation.

### Regulation in the individual model

The [new processes](../../../R/baseline_individual.R) use a constructed equilibrium at 400 or 800 free swimmers with $K=800$, the two curves and both placements. These sizes are software fixtures. During 12 months of joint exposure, a [separate calculation](../../../scripts/check_baseline_individual.R) recomputes the multiplier from the realised stock and recompiles the original steps each month. It scales egg output by $D$ or each of the first two annual survivals by $\sqrt D$. All [96 state and random-stream comparisons](individual-feedback.csv) agreed exactly. Four runs per case reconciled all 384 intervals in both ledgers and reproduced the same censuses, events and accounts on one and two workers. We did not assume that a nonlinear process evaluated at the mean reproduces the stochastic mean.

## Oxygen prediction

[Monthly profiles](../../../data/historical-forcing-monthly-2011-2025.csv) in the direct panel cover all three zones and layers throughout 2012–23. These are 12 complete pre-injection years with direct sonde saturation. We repeat 2014–23 for all available sites and the [six persistent sites](../v1-oxygen/matched-profiles.csv) in the two deeper layers. Four are in Table Head, one in Swan Basin and one in the WHA. The matched panel reuses observations and has its own aggregation. The two versions are dependent. Missing deployment detail plays no part in the oxygen scores.

The [held-year experiment](../../../R/baseline_oxygen.R) withholds each complete year in turn. A second experiment trains only on earlier years, starting with four. The July–June check excludes partial years and labels each by its final year. A block draw samples a complete training year. The null samples a training year independently for each calendar month, keeping the whole vector of measurements in that month. A third predictor is the training median for each month. The [scores](oxygen-scores.csv) average over zones within year and then over years. The spatial alternative `two_of_three` applies the threshold to the median across zones in each observed month.

For $L$, the longest run of monthly observations strictly below 40% saturation, the ranked probability score is

$$
\sum_{k=1}^{12}\big[\Pr(L\geq k)-\mathbf{1}(L_{\rm obs}\geq k)\big]^2.
$$

Smaller is better. A deterministic prediction gives absolute error in months. A spell crossing a year boundary is truncated there. For independent months, retain the probability mass that has yet to reach $k$ consecutive low observations in each trailing run length $0,\ldots,k-1$. Advance the length on a low month and reset it on other months. Discard the mass reaching $k$. One minus the surviving mass gives the exceedance probability. The [driver](../../../scripts/run_baseline_oxygen.R) checks against all 4,096 binary sequences under five probability vectors. The block forecast uses the empirical distribution of the training years.

- The [1,872 individual scores](oxygen-folds.csv) cover both thresholds (40 and 30%), both calendars, both training schemes, the available layers and four spatial summaries. Compare scores within each withheld year. Adjacent years, zones and overlapping training sets preclude a simple independent-month error calculation. In leave-one-year-out tests the average predicted block mean of $L$ equals the observed mean by construction. Neither this equality nor an identical marginal Brier score between the two ensembles establishes skill.
- The other outcome is each year's mean absolute change between adjacent monthly values in saturation percentage points. The block predictor averages those changes in the training years. The shuffled predictor averages all possible training pairs for each adjacent month. We use the absolute difference of each predictor from the held-year statistic, then average these errors. The same result applies at both thresholds, so the 28 comparisons count each calendar, panel, rule and layer once.
- Deep-water scores at 40% in the direct January–December comparison were 1.190 for whole years, 1.237 for shuffled months and 1.778 for the median. At 5–15 m they were 0.229, 0.227 and 0.250. With earlier years only, the six-site deep layer scored 1.399 versus 1.151 for the two ensembles, with whole years better in one year out of six. The data support a monthly continuity check but do not select a single future exposure model.

## From exposure to replacement

Let $g(x;m,k,f)=f+(1-f)\operatorname{logit}^{-1}[k(x-m)]$, with $x$ in percent saturation. The midpoint is halfway between the floor and one. The [monthly paths](../../../R/baseline_projection.R) retain the historical curve assumptions, all conditional.

| Process | Multiplier in a single month |
|---|---|
| Incubation at depth $d$, duration $u$ | $H^{1/u} g(x_d;32,0.15,0.10)^{1/u}$ |
| Juvenile, age under 48 months | $g(0.65x_{5–15}+0.35x_{>15};25,0.20,0.15)^{1/12}$ in addition to natural survival |
| Residual fishing on all free swimmers | $(1-0.002)^{1/12}$ |
| Separate acute event at ages 48 months and older | $(1-0.25)^{1/4}$ in each of the first four months of a repeated three-, six- or twelve-year period |

An inactive oxygen response sets $g=1$. The acute event runs exclude the two chronic responses. Animals crossing 48 months during the window only receive the older-animal loss in eligible months. The fishing input is treated as a finite annual probability, following the historical code. The standard path applies the measured 5–15 m series to the upper egg group stored under the broad label `0-15m`. The shallower variant uses the 0–5 m series. Movement follows survival and uses the original stationary transition kernel except in the HM restart. The hazard hypotheses are imposed on observed profiles. No model of how an intervention changes oxygen is used here.

### Periodic calculation

The [next-generation matrix](../../../R/baseline_renewal.R) has one type per natal zone and **first month of exposure** in a period of $P$ months. Each parent is initially an egg. For a share $w$ in deep water, first multiply the $u$ monthly oxygen modifiers in each layer separately. Weight the products by $1-w$ and $w$, then multiply by benign hatch survival and the female fraction. Redrawing depth monthly would give a different result.

Follow the female through each subsequent month with origin-specific survival, then movement. Multiply by cumulative natural survival and birthday-specific maturity, breeding probability and egg number. Sum surviving contributions into the appropriate cell for each natal zone and month. An individual originating in phase $t$ contributes new eggs at first exposure phase $t+u+12a$ modulo $P$ after breeding at birthday $a$. The sex factor appears once. The offspring are both-sex eggs, ready to undergo their own incubation. For the 144-month sequence this gives a $432\times432$ matrix.

The positive Perron root $\rho$ is a reproduction number per generation. Other eigenvalues can tie it in modulus. It is not an annual growth factor. With density absent, $E$ and $H$ enter the kernel as a common product. For fixed movement, age schedules and exposure,

$$
Y^*=\frac{EH}{\rho},\quad H^*=\frac{H}{\rho}\ \text{at fixed }E,\quad
E^*=\frac{E}{\rho}\ \text{at fixed }H.
$$

The [120 cases](renewal.csv) include calendar rotation and separate rescaling checks on the main panels and pulse scenarios. For **every** case the [driver](../../../scripts/run_baseline_renewal.R) uses the positive eigenvector to supply eggs over a full life span before phase one. It then stops supplying them, sets $E=E^*$, and runs a separate month-by-month population calculation. Every monthly laying count and the full returning state matched within $1.2\times10^{-14}$ in units of one mean egg per month. The calculation can vary $E$ even when the alternative $H^*$ would exceed one. The three high juvenile midpoint settings require $H^*=1.32$ to 1.88 if $E=24$. These are the only three values outside the 0.15–0.75 hatch range. With benign survival held at 0.55, 99 of the 120 algebraic egg thresholds lie below the design minimum of 18 eggs, so the entire specified egg range clears the threshold in those cases.

At a juvenile midpoint of 52%, the required products $EH$ are 38.21, 45.06 and 31.61 in the direct, common and matched panels respectively. The middle value exceeds the [provisional design ceiling](../conceptual-model.md) of 40 even with both inputs free to vary. This ceiling is a modelling choice. Extrapolating a threshold to diagnose infeasibility does not make that value an admissible input.

When the density argument is **held fixed**, the same reasoning gives $\rho(q)=D(q)\rho(0)$. With $R_0>1$ and $\rho(0)>1$, replacement requires

$$
q_{\rm BH}=\frac{\rho(0)-1}{R_0-1},\qquad
q_{\rm Ricker}=\frac{\log \rho(0)}{\log R_0}.
$$

In the joint reference case these are 0.3704 and 0.4530. At a fixed half capacity the reproduction numbers are 0.9151 and 0.9685. We recalculated the matrix and closed the cycle once by altering egg production and again by altering nursery survival. These ratios describe an imposed constant density input. In a time-varying population the density signal and the affected stage vary by cohort. No constant carrying capacity under oxygen stress is inferred.

### Order, midpoint and duration

The [order test](../../../scripts/run_baseline_order.R) draws 64 pairs of year permutations. Each pair shares a permutation of January. One uses that permutation for every month, the other gives February through December independent permutations. They keep all 144 monthly vectors once each. In [these draws](permutations.csv) all 64 differences were negative. The paired SD was 0.01254 and the Monte Carlo SE 0.00157. The larger [difference between averaging oxygen and averaging survival](order.csv) arises because exposure is passed through nonlinear functions. Averaging multipliers also removes variation across years and can change their joint behaviour. It is a diagnostic, without a claim of an optimal aggregation.

For the wider [incubation mixture](../../../R/baseline_timing.R), a mother allocates eggs independently among durations, irrespective of her own duration. The new matrix averages the duration-specific kernels before finding the Perron root. The dynamic check tracks the three subpopulations, pools their newly laid eggs monthly and reallocates them. Across the [12 matched comparisons](duration-exposure.csv), the largest relative change in $Y^*$ was 0.0039%. The [24 juvenile midpoint calculations](midpoints.csv) solve $\rho=1$ within the declared 10–52 bounds, with both timing assumptions, both maturity schedules, two stage responses and three panels. Every root was bracketed. The widest timing change in a midpoint was below 0.0028 percentage points.

### Regulated exposure paths

The [dynamic experiment](../../../scripts/run_baseline_stress.R) starts with all or half of every cohort of the 18 benign equilibria at age limit 13. Each uses its own productivity and stage proportions. Zone shares start at 55%, 25% and 20%. In the main run repeat the 12 years twice and append the first three years. In the sensitivity start with the 2018 phase and wrap the identical sequence. These profile years index a repeated test series. The clock has no prediction date.

[The table](regulated-stress.csv) gives seven census times for each of 288 paths. The first phase includes benign, residual fishing, and three biological exposure assumptions with fishing. The second phase repeats only those three exposure cases. The driver checks benign trajectories against the pooled calculation at every annual census. Scaling the entire joint-response population and capacity together by 6.25 preserves every monthly relative outcome tested. These runs use constructed histories from their start. Applying feedback to the density-independent January reconstruction would require separately modelling how it operated in the past.
