# Locked v1 Simulation Design & Conceptual Model — Maugean Skate (*Zearaja maugeana*) PVA

*Phase 2 Locked Blueprint (14 December 2026) — reconciled from independent blind cross-lab reviews by **Astra** (`gpt-6.3-astra`, OpenAI) and **Fable** (`claude-fable-5-2`, Anthropic) in [`phase2-cross-lab-review.md`](phase2-cross-lab-review.md).*

---

## 1. Central Scientific Question & Design Principles

> **Which feasible management actions perform consistently well across competing biological, environmental, and observation models, under what conditions do their rankings reverse, and which affordable interventions or monitoring observations would resolve those reversals soon enough to improve conservation outcomes?**

Core design rules for this [`BWBrook/OpenPVA`](https://bwbrook.github.io/OpenPVA/) (`v2.4.0` → `v2.5.0`) Individual-Based Model (IBM):

1. **Rank-robustness & active-adaptive management first:** Absolute extinction probabilities are reported **strictly conditional on structural models** as supporting diagnostics—never pooled as a single unconditional forecast.
2. **Provisional reference defaults preserved:** All Phase 1 numerical defaults in [`data/parameter-evidence.csv`](../../data/parameter-evidence.csv) and [`data/vital-rates.csv`](../../data/vital-rates.csv) are retained as a provisional reference case, never treated as settled empirical truth.
3. **Zero forced decline or baked-in remediation:** Population trajectories and policy rankings must emerge from competing physical/ecological mechanisms (`O1–O4`, `H0–HX`, recruitment manifold `C`), with zero imposed `Harvest` trends and zero unverified algebraic equivalence between oxygen injection and farm load reduction.
4. **Strict separation of process and observation:** Latent abundance, spatial occupancy, and pedigree kinship are simulated separately from size-selective gillnet CPUE, towed ARIS sonar, acoustic telemetry, and Close-Kin Mark-Recapture (CKMR) sampling.
5. **Dynamic parameter binding:** Phase 3 models must compute active fecundity, mortality, and longevity schedules dynamically from primitive parameters rather than relying on static CSV egg/hatchling columns.

---

## 2. Dual Temporal Clocks & Lifecycle Timing

Phase 3 maintains **two locked clocks** verified against deterministic analytical benchmarks before stochastic production:

| Component | Annual Demographic Benchmark (`dt = 1 yr`) | Seasonal Mechanistic Alternative (`dt = 0.5 yr` / monthly sub-steps) |
|---|---|---|
| **Engine timestep** | `1.0 yr` (fixed `1 November` post-breeding boundary) | `0.5 yr` (Austral Warm `Nov–Apr` / Cool `May–Oct`) with monthly event processing (or `dt = 1/12` if cleaner in `V0`) |
| **Biological timing** | Collapsed birth-pulse approximation (+ birth-flow sensitivity) | Explicit ~7-month benthic incubation (`3` egg-mo in season *s*, `4` in *s*+1, `2` hatchling-mo in *s*+1 for mid-season cohort; or exact monthly laying) |
| **Egg state** | Integrated annual egg-exposure probability `H(DO, T)` | Explicit immobile, dated, zone- and depth-assigned egg capsules (surviving independently of maternal death) |
| **Age variable** | Integer years since hatching | Integer months (or half-years) tracked separately for capsules vs. free-swimming skates |
| **Principal purpose** | Analytical verification & aggregation-error benchmark | Mechanistic inference (seasonal uplift vs. winter hypoxia) & policy ranking |

### 2.1 Annual Benchmark Pipeline (`dt = 1 yr`, 1 Nov Census)

For transition $t \to t+1$:
1. **`step_environment()`** — Generate harbour environmental trajectory and apply dated management actions.
2. **`step_catastrophe()` + `step_survival()`** — Apply spatial movement, environmental exposure, density feedback, and fisheries mortality to animals alive at $t$ (producing survivor fraction $S_a$).
3. **`step_age()`** — Increment survivor age ($a \to a+1$) with explicit terminal-age mask (`max_age` = `10`, `13`, or `17 yr`).
4. **`step_assign()` (Maturation & Eligibility)** — Update **irreversible** individual maturity via transition probability among remaining immature individuals:
   $$h_a = \frac{p_a - p_{a-1}}{1 - p_{a-1}}$$
   (females entering ages 4–7 under reference ogive: `0.15, 0.705882, 0.60, 1.0`), then draw annual breeding eligibility $b$ (testing independent Bernoulli `b = 0.85` vs. persistent resting/biennial state at matched long-run egg output).
5. **`step_mating()` + `step_reproduction()`** — Mate eligible individuals (under contemporary `M0` or stored-sperm `M1/M2` hypotheses), draw active female egg count $E$, apply integrated egg survival $H$, and create age-0 hatchlings with `offspring_female_prob = 0.50`.
6. **`step_introduce()` / `step_remove()`** — Apply dated captive collections, releases, and assisted translocations.
7. **`step_survey()` + `step_census()`** — Record size-selective observations and true population/pedigree state.

**Verified post-breeding projection & deterministic benchmarks** ($P_{a+1,a} = S_a$, $P_{0,a} = S_a m_{a+1}$):
- **Published benign reference ($b = 1.00$, $E = 24$, $H = 0.55$, $A = 13$):** $R_0 = 2.32270$, $\lambda = 1.13512$ ($r = 0.12674$).
- **Operational breeding reference ($b = 0.85$ applied to conditional active $E = 24$):** $R_0 = 1.97429$, $\lambda = 1.10685$ ($r = 0.10152$); **age-5 expected total hatchlings** $= 0.75 \times 0.85 \times 24 \times 0.55 = 8.415$.
- *(Note on fecundity definition: Retain both **conditional active-female $E = 24$** [operational reference, mean mature output $20.4$] and **unconditional mature-female mean $24$** [$E = 28.235$ when $b = 0.85$, preserving $\lambda = 1.13512$].)*

### 2.2 Seasonal Capsule Model & Verification Parity Gate

Store monthly hazards as primitives ($h_{\text{egg}} = -\ln H / 7$, $h_a = M_a / 12$) and map annual parameters across step $\Delta$ yr via:
$$S_a(\Delta) = S_a^\Delta, \qquad p(\Delta) = 1 - (1-p)^\Delta, \qquad \phi(\Delta) = \phi^\Delta, \qquad \sigma_{\text{innov}}(\Delta) = \sigma\sqrt{1 - \phi^{2\Delta}}$$
with acute heatwave/uplift catastrophe hazards concentrated in the Austral warm season (Nov–Apr; non-uniformly allocated). Every egg capsule tracks `(capsule_id, dam_id, sire_id(s), lay_month, elapsed_months, zone, depth_stratum, cumulative_DO_T_dose)`.

**Parity gates:**
1. *Collapsed birth-pulse test:* Reproduces $\lambda = 1.10685$ ($b = 0.85$) and $1.13512$ ($b = 1.00$).
2. *7-month incubation renewal benchmark:* Solving $1 = \sum_a l_a m_a \lambda^{-(a + 7/12)}$ under the operational 13-yr schedule must yield **$\lambda = 1.09765$**.
3. *Constant benign environment parity:* Seasonal model reproduces the annual benchmark growth rate within **$|\Delta r| < 0.002\text{ yr}^{-1}$** so any subsequent ranking divergence is strictly attributable to seasonal environmental mechanisms.

---

## 3. Joint Early-Life Demography, Longevity & Density Dependence

### 3.1 Joint Recruitment Manifold $C = \pi b E H J$

Because `E`, `H`, and juvenile survival `J` are jointly confounded under sparse data, independent parameter sweeps generate biologically implausible extremes ($\lambda > 1.5$) while missing crucial early-life trade-offs. Define cumulative hatch-to-age-4 survival $J = \prod_{a=0}^3 S_a$ and expected female recruits surviving to age 4 per mature female-year under benign conditions:
$$C = \pi b E H J, \qquad R_0 = C \cdot L_4$$
Under the operational reference ($b=0.85, E=24, H=0.55, \pi=0.50$), $J = 0.168045$, $C = 0.94273$, and $L_4 = 2.09423$ ($R_0 = 1.97429$).

**Joint sampling protocol (never re-solved after management alters vital rates):**
1. Fix a longevity, adult mortality, and maturation branch.
2. Draw latent productivity $C$ (spanning low-productivity near/below replacement up to high rajid capacity, bounded by comparative priors $r_{\max} \in [0.05, 0.20]\text{ yr}^{-1}$).
3. Draw $E \in [18, 120]$ and $H \in [0.15, 0.75]$ subject to the Taroona captive joint cap **$E \times H \le 40$** (reflecting ~79 surviving hatchlings across >400 eggs / ~2 eggs every 4 days).
4. Solve residual $J = C / (\pi b E H)$ and distribute $-\ln J$ across ages $0..3$ using hazard weights $w_a$ ($\sum w_a = 1$: reference shape vs. neonate-heavy vs. late-juvenile-heavy), rejecting draws with annualised juvenile $S_a \notin [0.25, 0.75]$ or $S_{\text{juv}} > S_{\text{adult}}$.

**Three matched-$C$ discrete archetypes** (identical $C = 0.94273$, $R_0 = 1.97429$, $\lambda = 1.10685$, isolating the egg-improvement vs. headstarting ranking reversal):

| Archetype | Active Eggs ($E$) | Benign Egg Survival ($H$) | Hatch → Age 4 ($J$) | Management Sensitivity |
|---|---:|---:|---:|---|
| **A (Reference)** | `24` | `0.550` | `0.16804` | Favours 40 age-1 releases (`+3.916` age-4 F) over `+1.8 pp` wild egg survival (`+3.085`) |
| **B (High-fecundity, low-egg-surv)** | `90` | `0.147` | `0.16804` | Wild egg survival becomes high-leverage |
| **C (High-fecundity, low-juv-surv)** | `60` | `0.450` | `0.08190` | Reverses ranking (`+1.8 pp` egg survival `+3.085` beats 40 age-1 releases); testable via ARIS juv:adult ratio |

### 3.2 Longevity (`10 / 13 / 17 yr`), Indirect $M$, Maturity & Density Dependence

- **Longevity contrasts:** Separate **cap-only** (holding reference $M$, changing terminal age $A \in \{10, 13, 17\}$ → operational $\lambda = 1.0976, 1.1069, 1.1094$) from **mortality-updated** (updating Chen–Yuan $M_{CY}(A)$ across all ages → $\lambda = 1.0624, 1.1069, 1.1381$; $R_0 = 1.465, 1.974, 2.462$) and **$\lambda$-anchored** (re-solving early life to isolate adult lifespan buffering). Note that observed max age `10 yr` ($n=44$) places `17 yr` in tension unless impact-era mortality truncated older cohorts.
- **Natural mortality structure:** Retain the 3-method mean (`Peterson & Wroblewski 1984`, `Chen & Yuan 2006`, `Jensen 1996`) as reference shape, adding an uncertain adult hazard multiplier spanning `Then et al. (2015)` ($M \approx 0.47\text{ yr}^{-1}$ at 13 yr). Separate natural $M$ cleanly from chronic hypoxia mortality.
- **Maturity ogive:** Retain `p_mature` as one branch and add `p_mature_vbgf` (logistic evaluated on `van Werven et al. 2025` VBGF at `TL50 = 665 mm F / 633 mm M`, yielding `A50 = 5.27 yr F / 5.40 yr M`) plus individual growth variance.
- **Density dependence:** Test (1) weak density feedback, (2) Beverton–Holt nursery recruitment feedback on ages `0–1`, and (3) benthic-habitat-scaled capacity, testing placement before vs. after DO mortality, allowing transient $N > K$, and calibrating equilibrium explicitly (avoiding double-counting physiological DO mortality with DO-shrunk $K$).

---

## 4. Vertical & Horizontal Spatial Architecture

Macquarie Harbour is structured into **3 horizontal zones × 3 depth strata**, with **Bathurst Harbour** as a completely isolated fourth patch (`init_share_bathurst = 0.00`, `disp_coastal_bathurst = 0.00` identically across all models; accessible strictly via explicit management translocation):

```mermaid
flowchart LR
    subgraph MH["Macquarie Harbour (3 Zones x 3 Depth Strata)"]
        TH["MH_TableHead<br/>0-5m | 5-15m | >15m<br/>Ref share: 55%"]
        SB["MH_SwanBasin<br/>0-5m | 5-15m | >15m<br/>Ref share: 25%"]
        WHA["MH_WHA<br/>0-5m | 5-15m | >15m<br/>Ref share: 20%"]
        TH <-->|"Calibrated null Q (preserves 55/25/20)<br/>vs. DO-avoidance redistribution"| SB
        TH <-->|"Total departure prob = disp_mh_annual"| WHA
        SB <-->|"Zone-by-depth exposure"| WHA
    end
    BH["Bathurst Harbour (TWWHA)<br/>N0 = 0, natural dispersal = 0<br/>Assisted translocation + unknown-cause branch"]
    TH -.->|"Explicit management transfer only<br/>(donor cost tracked)"| BH
```

- **Non-artefactual dispersal:** `disp_mh_annual` (`0.10 yr⁻¹`) is defined strictly as **total annual departure probability** from a zone. Under the null movement hypothesis (`M_null`), off-diagonal transition rates $q_{ij}$ are calibrated to satisfy detailed balance with the `55 / 25 / 20` initial composition so Markov mixing never manufactures a spurious WHA increase without DO forcing.
- **Zone-by-depth egg & mobile habitat distributions:** Because eggs are recorded across `2–52 m` and `5–30 m` (not universally `>15 m`), test **shallow-weighted** (`0–15 m`), **intermediate-mixed**, and **deep-weighted** (`>15 m`) capsule deposition weights (`egg_depth_deep_share = 0.50`, range `0.15–0.85`).
- **Factor-based spatial DO covariance:** Replace the uniform `0.70` correlation matrix in `O2–O4` with a two-factor structure (shared deep marine-basin factor + freshwater Gordon-inflow factor) reproducing strong positive correlation among deep basin sites (`KR1, C10, C8, WH2, CH5, CHE`) and negative correlation with southern/shallow sites (`GR1, GR2, CHN, WH1`).

---

## 5. Alternative Oxygenation Response Models (`O1–O4`) & Hazard-Scale Catastrophes

### 5.1 Four Environmental Oxygenation Models

| Model | Physical & Biogeochemical Structure | Policy & Ranking Consequence |
|---|---|---|
| **`O1` — Well-mixed scalar benchmark** | Shifts harbour DO via attributable farm fraction $\alpha \in [0.3, 1.0]$ and scalar offset $D_{\text{net}} = D_{\text{farm}} - \eta_{\text{eff}} I$, capped at pre-2009 equilibrium (`55%`). | Optimistic upper bound on substitutability; benchmark boundary $\eta_{\text{eff}} = 0.5 D_{\text{farm}} / I$ (`0.50` at `10.3 t/d`). |
| **`O2` — Spatial & depth-confined plume** | `~30 m` injection enters deep (`>15 m`) stratum with finite kernel (`~2 km` lateral, `5–10 m` vertical, `o2_plume_habitat_overlap = 0.35`, non-linear in $I$). `5–15 m` chronic DO largely unimproved by deep injection. | Deep oxygenation aids deep eggs and mitigates uplift severity, but misses shallow eggs/adults; farm cuts act harbour-wide. |
| **`O3` — Biogeochemical copiotroph & sediment lag** | `O2` plus transient microbial drawdown (`0.96 mg/L/d` experimental surge conditional on labile substrate, never applied continuously harbour-wide) and `2–4 yr` benthic legacy lag (`farm_sediment_recovery_lag_yr = 3.0`) after load cuts. | Diminishing marginal returns to injection; outage vulnerability; delayed vs. sustained farm-cut gains. |
| **`O4` — Recharge-limited compartment mass balance** | `O3` plus explicit river discharge (`<200 m³/s`) & halocline (`≤6 m`) recharge gates, wet-summer recharge failure regimes (2025/26 analogue), warming solubility loss, and uplift events. | Flow-window management and source reduction diverge sharply from mechanical injection across wet vs. dry climate regimes. |

**Separate demand accounting boundaries:** `aquaculture_o2_demand_tpd = 10.3 t/d` (IMAS/EPA whole-harbour mitigation target) and `4.85 t/d` (Wallis 2024 lower-layer accounting) are modelled as **distinct physical accounting systems**, never swapped into each other's mass budget. Distinguish **nominal injection** (`4.0`, `10.3`, `12–14 t/d`), **retained dissolved $\text{O}_2$**, and **habitat-overlapping $\text{O}_2$**.

### 5.2 Stage Exposure & Hazard-Scale Catastrophes

- **DO dose–response alternatives:** Compare (1) smooth logistic on stratum DO (`do_adult_half_surv_pct = 18%`, `do_egg_half_surv_pct = 32%` with explicit slope parameters), (2) cumulative $\text{O}_2$-deficit × temperature hazard integral $D_g = \int [(c_g - DO_g(t))/c_g]_+^{\nu_g} \exp(\gamma_g (T - T_*))\,dt$ with $S_g = S_{g,0}\exp(-\kappa_g D_g)$, and (3) threshold-duration damage. Test `egg_hatch_surv_hypoxic_floor = 0.0` alongside `0.10`.
- **Hazard-scale catastrophes (eliminating `>1` probability overflow & double-counting):**
  $$p_g = 1 - (1 - p_{\text{adult,excess}})^{k_g}$$
  where `p_adult,excess` represents acute mortality *beyond* baseline $M$ and chronic DO (`~15%` excess from `11/25` observed 2019 telemetry deaths minus `~7/25` expected baseline deaths, retaining Grant's `14/25` censoring assumption strictly as a historical sensitivity). Never apply both resolved DO/temperature extremes and an unresolved catastrophe shock to the same mortality event.

---

## 6. Competing Monitoring Hypotheses, Observation Models & Hindcast Protocol

### 6.1 Seven Competing Explanations for 2014–2025 Patterns

Run as constrained mechanistic hypotheses/mixtures sharing identical known intervention dates (1 Nov 2023 soak rules, 1 Nov 2024 recreational ban):

| ID | Dominant Mechanism | Distinguishing Signature |
|---|---|---|
| **`H0`** | Negative control (weak directional demography, stable $q$) | Survey variance alone tested against observed transitions |
| **`HE`** | Oxygen-dependent embryo pulse survival | Cohort strength tracks egg-habitat DO with 4–5 yr gear selectivity lag |
| **`HJ`** | Post-hatch juvenile bottleneck | Substantial hatching offset by nursery/benthic juvenile survival bottlenecks |
| **`HA`** | Episodic adult mortality & survival recovery | Step shifts in adult abundance/composition tied to 2019-style events |
| **`HM`** | Inter-zone redistribution vs. local demography | WHA catch surge driven by movement/residence shifts (tested against `10/10` same-site tag recaptures) |
| **`HQ`** | Seasonal availability & gear catchability (`2024` Aug–Oct window, vertical compression) | Large CPUE/juvenile-odds swings (`5.25×` CPUE, `14.2×` juvenile odds) with stable latent $N$ |
| **`HX`** | Constrained mixed demographic + observation response | Combined cohort resonance (`2006–08` bulge aging out across `10/13/17 yr` longevities) + DO + variable $q$ |

### 6.2 Observation Models & `N0` State-Variable Sensitivity

- **CPUE count model:** Negative-binomial deployment/site–season catches ($\mu_i = e_i q_0 \sum_{a,s} N_{z,a,s,t} v_{z,a,s,t} g(L_{as}) \exp(X_i\beta)$) comparing constant $q$, DO/depth-dependent availability, and constrained random-year $q$. Smooth logistic length selectivity `g(L)` (`cpue_selectivity_l50_mm = 560 mm`, `slope = 0.025 mm⁻¹`) replaces the unmeasured `0.20` step (which predicts `~57%` `<600 mm` catch share vs. `18.6%` observed; `0.20` kept strictly as benchmark).
- **Composition & derived age:** Multinomial / Dirichlet-multinomial length samples pushed through IMAS's inverse-VBGF estimator so simulated median ages share identical statistical dependence with observed series.
- **Additional likelihoods & indices:** Tag-recaptures (`10/317`, all at release site), 2019 acoustic telemetry (`11/25` dead, `7` censored), towed ARIS swept-area index, and CKMR parent-offspring / half-sibling pair simulator.
- **`N0 = 3,177` estimand branch:** Test `3,177` as (a) all free-swimming skates `0+` vs. (b) gear-vulnerable skates (`≥~550–600 mm`, implying `~17,000–28,000` total free-swimming skates unless gear selectivity differs).

### 6.3 Tightened Conditional Historical Reconstruction & Pre-Registration (`V1`)

1. **Spin-up & environmental forcing:** Spin up from `~2005` through the `2009` DO shift (testing whether the apparent post-2009 birth decline is partly a 2014 selectivity truncation artefact). Until public spatially/seasonally resolved 2014–2025 forcing tables are compiled in Phase 3, treat historical runs explicitly as *conditional historical reconstructions*.
2. **Predictive partitions:** Fit nuisance parameters on `2014` + `2021–2022` and evaluate out-of-sample on `2023–2025` (plus reversed partition).
3. **Discriminating-power screen & discrepancy test:** Compute prior-predictive pass rates first and drop any pattern passed `>80%` across all hypotheses. Replace Pattern 4 with site-level trends (`TableHead`, `SwanBasin`, `WHA`) after removing the symmetric dispersal artefact. Reject hypotheses with simulation-calibrated multivariate tail probability $p < 0.05$.
4. **True out-of-sample lock:** Pre-register each hypothesis's predicted **2014–2024 CKMR adult $N$ and adult survival** before CSIRO NESP 4.25 final numbers are published.

---

## 7. Management Action Portfolio, Rank-Robustness Estimands & Active-Adaptive Management

### 7.1 Clean Separation of Actions (`A0–A17`), Climate States & Diagnostics

Move `S_Grant2023_Parity` strictly into `V0` verification and cross **Actions** against **States of Nature** (`Baseline warming` vs. `Adverse wet/El Niño recharge failure`) and **Structural Models**:

| Action ID | Intervention Specification (Common Post-Nov 2024 Fisheries Background) | Category / Feasibility Note |
|---|---|---|
| **`A0`** | No mechanical oxygenation counterfactual, existing farm load (`10.3` / `4.85` accounting) | Counterfactual baseline |
| **`A1`** | Sustained `4 t/d` MHOP injection (`Wombat` pilot capacity) | Engineering (demonstrated scale) |
| **`A2`** | Committed `10.3 t/d` oxygenation offset (mid-2026 EPA directive) | Committed policy baseline |
| **`A3`** | Over-offset `13.7 t/d` nominal injection (`~10.3 t/d` at `0.75` efficiency) | Engineering upper target |
| **`A4`** | `50%` aquaculture organic/N load reduction (`2–4 yr` sediment lag in `O3/O4`) | Source reduction |
| **`A5`** | `100%` aquaculture load removal | Ecological upper benchmark |
| **`A6`** | Hydro environmental flow-window management (conserving annual volume, aiding `<200 m³/s` windows) | Hydrological (feasibility sensitivity) |
| **`A7` / `A8`** | Release `40` / `80` age-1 Taroona juveniles/yr (`5-yr` pulse vs. sustained; donor removals & dam count tracked) | Ex-situ supplementation |
| **`A9`** | Assisted Bathurst founding (`30` individuals over `3 yr`, donor cost charged to MH) | Ex-situ translocation |
| **`A10–A13`** | Portfolios: `A10` (`A2+A4`), `A11` (`A4+A6`), `A12` (`A2+A4+A6`), `A13` (`A12+A7`) | Multi-lever portfolios |
| **`A14`** | Opportunity-cost control: allocate `A9` founder-equivalent cohort to Macquarie Harbour (`A7`-style) | Measures Bathurst opportunity cost |
| **`A15`** | Wild egg rescue & Taroona headstarting (`50` wild eggs/yr) | Early-life targeted intervention |
| **`A16`** | **Passive-adaptive rule:** Trigger load cut if stratum DO stays below threshold for 2 consecutive seasons | Closed-loop regulation |
| **`A17`** | **Active-adaptive experiment:** Staged MHOP siting with paired control zones holding total $\text{O}_2$ fixed | Deliberate learning design |

Report **ecological Pareto frontiers** and **break-even cost / efficiency boundaries** (e.g., $\eta_{\text{eff}} = 0.5 D_{\text{farm}}/10.3$) so combined portfolios (`A12–A13`) are never ranked trivially superior without feasibility/cost trade-offs.

### 7.2 Primary Utility, Rank-Robustness & Value-of-Information (VoI) Estimands

Primary ecological utility rewarding sustained wild-born persistence:
$$U(a) = \frac{1}{27}\sum_{t=1}^{27}\log\!\left(1 + N^{MH,\mathrm{wildborn}}_{\mathrm{mature},t}(a)\right)$$
paired with risk constraints ($P(\min_t N_{\text{mature},t} < 50)$, $P(N_{\text{mature},27} < 50)$, EMA, $3 \times T_{\text{model}}$ & 100-yr conditional diagnostics), Bathurst self-sustaining $F_2$ persistence, and global 2-population persistence.

- **Rank-robustness metrics (computed across equal weights, defensible evidence weights, and weight-free robustness envelopes):** Pairwise CRN advantage $V(a)-V(b)$ and dominance probability; near-optimality fraction within materiality tolerance $\epsilon = \log(1.05)$; minimax & 95th-percentile regret; Kendall's $W$; and PRIM/CART ranking-reversal boundaries.
- **Active-adaptive MSE & VoI (`Fixed`, `Passive Adaptive`, `Active Adaptive` [reviews at yr 2 & yr 5 using simulated observations only], `Perfect Information`):** Calculate `EVPI`, partial `EVPI` per uncertainty axis, `EVSI(d)` for each monitoring stream, and net Value of Adaptation after implementation/delay/sacrifice costs:

| Monitoring / Experimental Stream | Primary Uncertainty Resolved | Expected Ranking Leverage |
|---|---|---|
| **EPA DO strings + MHOP on/off experiment** | `O1–O4`, transfer efficiency, plume overlap, wet-year failure | **Very High** (resolves MHOP vs. load-cut vs. flow rankings) |
| **Wild egg-depth & in-situ capsule fate** | `egg_depth_deep_share`, $H(DO,T)$, dose duration | **Very High** (governs whether deep injection reaches eggs) |
| **Towed ARIS paired with nets** | Juvenile:adult ratio (`A/B` vs. `C`), length selectivity `g(L)` | **Very High** (resolves headstarting vs. egg-habitat levers) |
| **Taroona reproductive & hypoxia trials** | `E × H` joint cap, dam skew, egg DO dose-response | **High** (especially for supplementation & genetics) |
| **NRE acoustic telemetry (with depth)** | `HM` vs. `HQ`, vertical habitat use, event survival/censoring | **High** (separates availability from redistribution/mortality) |
| **CSIRO NESP 4.25 CKMR** | Adult $N$, trend (`H1` vs. `HQ`), adult $S$, `N0` definition | **High for urgency & supplementation; conditional for DO rankings** |
| **Hydro recharge & release/genomic tracking** | `<200 m³/s` flow response, `0.70` post-release survival, `B` & skew | **High for flow lever, Taroona design & Bathurst founding** |
| **Bathurst habitat/prey/substrate survey** | `bathurst_extirpation_persists_prob` & viable $K$ | **Essential gate before Bathurst translocation** |

---

## 8. Genetics, Inbreeding Depression & Founder Design

- **Verified `OpenPVA::inbreeding_multiplier(inbreeding, lethal_equivalents)` convention:** Direct inspection of `OpenPVA v2.4.0` confirms `exp(-lethal_equivalents * inbreeding)`, meaning the parameter represents the **haploid slope $\beta = 2B/2$** rather than diploid lethal equivalents $2B$.
- **Four inbreeding branches (`G0–G3`):** Test `G0` ($2B = 0, \beta = 0$, purged baseline), `G1` ($2B = 3.14, \beta = 1.57$, juvenile survival), `G2` ($2B = 6.29, \beta = 3.145$, split across egg + juvenile survival), and `G3` ($2B = 12.0, \beta = 6.0$, full-lifecycle per O'Grady et al. 2006), conserving cumulative lifetime load across expressed stages and using incremental $\Delta F$ relative to founder baseline.
- **Mating & sperm storage (`M0–M2`):** Compare `M0` (random eligible male), `M1` (single stored sire across steps), and `M2` (multi-sire stored sperm with paternal skew), reporting contributing dams/sires, family-size variance, and Ryman–Laikre wild $N_e$ dilution (`taroona_founder_dams` $\in \{1, 4, 12\}$).
- **Bathurst establishment realism:** Include `bathurst_extirpation_persists_prob` (`0.50` default, testing `0–1`) and constrained `bathurst_k_free_swimming` (`1,500`, `[300, 4000]`), defining success conservatively via self-sustaining locally born $F_2$ adults after supplementation ceases.

---

## 9. Staged Ensemble Architecture (`V0–V5`), CRN Protocol & `V0` Acceptance Tests

### 9.1 Six-Stage Workflow
- **`V0` — Deterministic & IBM Verification (15 Acceptance Tests):**
  1. Published benign analytical reference: $R_0 = 2.32270, \lambda = 1.13512$;
  2. Operational breeding reference ($b = 0.85$): $R_0 = 1.97429, \lambda = 1.10685$;
  3. Historical Grant parity (uncapped `s13` in fertility): $R_0 = 1.27444, \lambda = 1.02797$;
  4. Corrected collapsed Grant schedule: $R_0 = 1.86547, \lambda = 1.09856$;
  5. 7-month birthday-laying renewal benchmark: $\lambda = 1.09765$ (and seasonal-vs-annual benign parity $|\Delta r| < 0.002$);
  6. Age-5 expected operational total hatchlings $= 8.415$;
  7. Capsule timing: zero hatching before 7 months and zero unaccounted post-hatch interval;
  8. Maternal independence: egg capsules survive/die by local exposure after dam mortality;
  9. Matched-productivity ranking reversal: `E=24, J=0.168` vs. `E=45, J=0.090` reproduces Astra's `+1.8 pp` egg vs. `40` age-1 release reversal;
  10. Strict cohort accounting (`all(summarise_accounting(res)$reconciled)` across eggs, hatchlings, deaths, ageing, movement, transfers);
  11. Bathurst isolation: $N_{\text{Bathurst}} \equiv 0$ without explicit transfer;
  12. Oxygen mass-unit conservation & zero injection = zero effect;
  13. Observation independence: changing `step_survey()` parameters leaves latent trajectories bit-identical;
  14. Null-intervention zero paired difference + serial/parallel/worker-count seed parity;
  15. Adaptive-controller causality: yr-2/yr-5 decision rules access simulated observations only.
- **`V1` — Hindcast Competition (`2005–2025`):** Conditional historical reconstruction + `H0–HX` rejection screen + pre-registered CKMR predictions.
- **`V2` — Fractional-Factorial Rank-Flip Screen:** 16-run two-level fractional factorial over all structural factors + matched-`C` vs. uncertain-`C` screen, promoting every factor that flips pairwise rankings into `V3`.
- **`V3` — Core Structural Ensemble + LHS Parametric Layer:** Admissible core models × actions × climate states, with pre-generated **shared exogenous environmental/catastrophe tapes** per replicate (separate RNG streams for environment, demography, observation, introductions—never relying solely on `seed_by = TRUE`), sequential replicate expansion near zero-straddling ranking boundaries, and explicit 4-way variance reporting (MCSE, process variance, parametric uncertainty, structural divergence).
- **`V4` — Active-Adaptive MSE & VoI (`EVPI`, `EVSI`, Value of Adaptation)** + **`V5` — 100-yr Conditional & Pedigree/Inbreeding Diagnostics**.

---

## 10. Provisional `OpenPVA v2.4.0` Architectural Boundary & `v2.5.0` Watch-List

Zero items are logged in [`docs/openpva-v2.5-backlog.md`](../openpva-v2.5-backlog.md) until Phase 3 runnable models prove genuine generalisable friction with a reprex:

| Mechanism | Phase 3 `v2.4.0` Implementation Route | Potential `v2.5.0` Relevance |
|---|---|---|
| Annual life table, maturity, survival, census | Native `pva_model() |> step_*()` | Low (core works natively) |
| Physical harbour $\text{O}_2$ compartments (`O2–O4`), plume geometry, copiotrophs | Local `pva_process()` / exogenous forcing tape | Harbour-specific (keep in `R/`) |
| Dated 7-month egg capsules & `dt < 1` sub-annual timing | Local capsule state + `step_process()` | **High** (delayed stage / `dt`-aware `life_table_metrics()`) |
| DO-avoidance state-dependent dispersal | Local `step_process()` (testing `step_dispersal()` first) | **Medium–High** (if callback access proves limiting) |
| Multi-sire / stored-sperm parentage & identity-preserving transfer | Local `step_process()` (testing `mate_field` & `step_dispersal` first) | **Medium–High** (general elasmobranch/reptile mating & translocation) |
| Length-selective NB survey & CKMR kin-pair likelihoods | `step_survey()` + local observation/inference helpers | Local observation wrappers (possible CKMR helper) |
| Metadata columns in `rates` tables (`notes`, `source`) | Omitted from `data/vital-rates.csv`; documented in `data/README.md` | **Medium** (confirmed authoring ergonomics candidate) |
