# Conceptual Model & Phase 1 Design Blueprint — Maugean Skate (*Zearaja maugeana*) PVA

*Prepared 7 December 2026 for Barry W. Brook's Phase 1 review prior to Phase 2 independent cross-lab critiques (Astra / OpenAI Codex and Fable / Anthropic Claude).*

---

## 1. Design Philosophy: Learning from Grant et al. (2023) & Brook (2024)

This Individual-Based Model (IBM) is built on [`BWBrook/OpenPVA`](https://bwbrook.github.io/OpenPVA/) (`v2.4.0` → `v2.5.0`) to replace deterministic trend extrapolation with a **mechanistic, pattern-oriented, two-sex, spatially structured PVA**:

1. **Zero forced secular decline:** Trajectory decline, stabilisation, or recovery must *emerge* from bottom-up links between hydro-climate/aquaculture dissolved oxygen (DO), acute hypoxia/uplift catastrophes, stage-specific vital rates, density dependence, and fisheries removals—never from top-down `Harvest` tuning.
2. **Auditability from source CSVs:** Every scalar parameter and age-by-sex vital rate binds directly from [`data/parameter-evidence.csv`](../../data/parameter-evidence.csv) and [`data/vital-rates.csv`](../../data/vital-rates.csv) into `OpenPVA::pva_model()` so provenance, plausible bounds, and compiled equations are inspected via `describe_parameters()` and `describe_model()`.
3. **Explicit separation of ecological state and observation bias:** Standardised IMAS gillnet CPUE under-samples juveniles (`<600 mm TL`) and responds to spatial/seasonal catchability shifts (`Woolley et al., 2026`). The model tracks *true* biological state (`N_alive`, `N_mature`, `N_recruits`, pedigree kinship) alongside a simulated *observation layer* (`step_survey`) for hindcasting.
4. **Two-sex & pedigree-capable IBM:** Tracks both sexes (faster male growth per `van Werven et al., 2025`; earlier male maturity per `Awruch et al., 2021`), sperm-storage/multi-paternity sensitivities, and optional pedigree/neutral-locus tracking (`pedigree = TRUE`, `n_loci`) to quantify genetic drift, effective population size ($N_e$), and founder management in supplementation or Bathurst translocation scenarios.

---

## 2. Lifecycle Order & Temporal Resolution (`dt`)

### 2.1 Annual Baseline Pipeline (`dt = 1 yr`, Post-Breeding Census)

Under `dt = 1 yr`, benthic egg incubation (~7 months) is represented implicitly as an annual DO- and catastrophe-mediated egg-to-hatchling survival multiplier `S_egg(DO_zone, cat)` inside reproduction, avoiding the artificial 5-month "missing time" lag of Grant et al. (2023). The deterministic benign female life table (`data/vital-rates.csv`, `p_surv_benign` × `hatchlings_benign` with `female_prob = 0.50`, `plus_group = FALSE`) verified via `OpenPVA::life_table_metrics()` gives:

- $\lambda_{\max} = 1.1351\text{ yr}^{-1}$ ($r_{\max} = 0.1267\text{ yr}^{-1}$),
- Net reproductive rate $R_0 = 2.3227$,
- Generation time $T_c = 6.40\text{ yr}$ (cohort $G_{\text{coh}} = 6.92\text{ yr}$).

Mapped onto `OpenPVA` pipeline steps:

1. **`step_environment()`** — Updates Macquarie Harbour hydro-climate anomalies, aquaculture O₂ demand vs. MHOP offset, warming trend, and spatially correlated zone DO (`DO_TableHead`, `DO_SwanBasin`, `DO_WHA`, `DO_Bathurst`).
2. **`step_catastrophe()`** — Draws acute summer heatwave / westerly storm-uplift hypoxia shocks (`p ≈ 0.15 yr⁻¹` baseline; higher under El Niño / climate stress), applying excess mortality across mobile stages and flagging egg/recruit shock.
3. **`step_survival()`** — Applies baseline natural survival (`rate("p_surv_benign")`), smooth logistic DO mortality modifier (`do_adult_half_surv_pct = 18%` sat for ages 1+; steeper for age 0), juvenile Beverton–Holt/ceiling habitat-capacity feedback, and residual gillnet mortality (`pre2024 = 0.02 yr⁻¹` → `post2024 = 0.002 yr⁻¹`).
4. **`step_dispersal()`** — Moves adults/sub-adults among Macquarie Harbour zones (`TableHead`, `SwanBasin`, `WHA`) via either fixed Markov rates (`disp_mh_annual = 0.10 yr⁻¹`) or DO-gradient avoidance redistribution (`disp_coastal_bathurst = 0` unless translocation active).
5. **`step_age()`** — Increments age by `1L` (terminal cap at `max_age = 13` tested against `10` and `17`).
6. **`step_mating()` + `step_reproduction()`** — Asynchronous discontinuous female breeding (`p_mature * breeding_prob_baseline`), drawing total eggs (`wild_eggs_per_mature_female = 24.0`, plausible `18–120`) multiplied by zone-level benthic egg hatching survival `S_egg(DO_zone, cat)` (`0.10–0.55`), producing age-0 hatchlings with `offspring_female_prob = 0.50`.
7. **`step_introduce()`** *(scenario-dependent)* — Releases headstarted Taroona captive-bred juveniles into Macquarie Harbour or experimental founder cohorts into Bathurst Harbour.
8. **`step_survey()`** *(hindcast/MSE)* — Simulates size-selective gillnet CPUE (`cpue_juv_selectivity_mult = 0.20` for `<600 mm`) and ARIS sonar detection.
9. **`step_census()`** — Logs total abundance, mature adults (`F`, `M`), age-0 recruits, zone counts, mean DO, and pedigree inbreeding ($F$) / allelic diversity.

### 2.2 Alternative Temporal Resolution: Semi-Annual (`dt = 0.5 yr`)

A `dt = 0.5 yr` variant would split each year into **Austral Warm/Uplift Season (Nov–Apr)** and **Cool/Stratified Low-DO Season (May–Oct)**, explicitly tracking the ~7-month benthic egg capsule as a dedicated immobile `egg` stage (`age = 0` eggs vs `age >= 1` mobile skates). This eliminates seasonal aggregation error at the cost of extra ageing/stage bookkeeping in `OpenPVA` (`step_age` increments in integer steps unless custom `dt` ageing is used). **Phase 1 recommendation:** Lock `dt = 1 yr` for v1 baseline + hindcast parity, and ask Phase 2 reviewers whether a `dt = 0.5 yr` structural sensitivity branch is warranted.

---

## 3. Abstract 4-Patch Spatial Structure

Macquarie Harbour (`~280 km²`, verified preferred habitat `3,455 ha`, potential `6,975 ha`) is partitioned into three ecologically distinct sub-zones matching IMAS standardised monitoring sites and CSIRO/Marine Solutions oxygen gradients, linked to Bathurst Harbour (`~16 km²` historical AOO) as a fourth dormant/translocation patch:

```mermaid
flowchart LR
    TH["MH_TableHead (North/Central)<br/>55% of 2014 N; higher marine recharge<br/>~1.5 km W of salmon pens"]
    SB["MH_SwanBasin (West/Pine Cove)<br/>25% of 2014 N; shallow shelf refuge<br/>declining 2022-2025 CPUE"]
    WHA["MH_WHA (South/World Heritage)<br/>20% of 2014 N; persistent deep hypoxia<br/>rising 2023-2025 adult catch share"]
    BH["Bathurst Harbour (TWWHA Refuge)<br/>N0 = 0 (functional extirpation)<br/>80-100% DO; pristine hydrology"]

    TH <-->|"disp_mh_annual ~ 0.10/yr<br/>(or DO-gradient shift)"| SB
    TH <-->|"disp_mh_annual ~ 0.10/yr<br/>(adult redistribution)"| WHA
    SB <-->|"disp_mh_annual ~ 0.05/yr"| WHA
    TH -.->|"Natural dispersal = 0<br/>Assisted translocation only"| BH
```

- **Why 3 MH sub-zones matter:** `Marine Solutions (2023)` and `Wild-Allen et al. (2020)` established strong spatial hypoxia structure (Strahan/North `4–14%` hypoxic volume vs WHA `23%`, with deep central basin DO negatively correlated with southern shallow inflows), while `Woolley et al. (2026)` proved that 2023–2025 CPUE divergence (WHA rising while Table Head & Swan Basin fell) requires adult spatial redistribution rather than homogeneous panmixia.
- **Why Bathurst Harbour is included cleanly:** Setting `init_share_bathurst = 0.00` and `disp_coastal_bathurst = 0.00` reflects `Moreno et al. (2026)` without biasing baseline Macquarie Harbour extinction risk, while enabling explicit evaluation of **assisted translocation** (NRE Tas 2024 CAP Action).

---

## 4. Mechanistic Dissolved-Oxygen, Hydro-Climate & Hypoxia Dose–Response Architecture

```mermaid
flowchart TD
    R["Freshwater Inflow & Hydro Regulation<br/>(Mean 351.8 m3/s; recharge <200 m3/s)"] --> DO
    C["Climate Warming & Storms<br/>(+0.55 C/decade; El Nino / 2025-26 wet summer)"] --> DO
    AQ["Aquaculture Net O2 Demand<br/>(10.3 t/d IMAS/EPA vs 4.85 t/d Wallis)"] --> NET["Unmitigated O2 Deficit"]
    OX["MHOP Oxygenation Offset<br/>(0-10.3 t/d x efficiency 0.75)"] --> NET
    NET --> DO["Zone Mid-Bottom DO (% sat)<br/>AR(1) phi=0.55, SD=10%, zone corr=0.70"]
    C --> CAT["Acute Uplift / Heatwave Catastrophe<br/>(p = 0.15/yr baseline)"]

    DO --> EGG["Benthic Egg Hatching S_egg<br/>(half-surv = 32% DO; range 0.10-0.55)"]
    DO --> JUV["Juvenile (0-3) Survival & K<br/>(high sensitivity + density feedback)"]
    DO --> AD["Adult (4-13) Survival & Movement<br/>(half-surv = 18% DO; Morash 2020 tolerance)"]
    CAT --> AD
    CAT --> JUV
    CAT --> EGG
```

Key mechanistic properties:
- **Aquaculture-oxygenation net offset:** Effective net anthropogenic O₂ stress scales smoothly with `(aquaculture_o2_demand_tpd - mhop_offset_tpd * mhop_effective_efficiency)`, shifting mean harbour DO between the pre-2009 equilibrium (`55%` sat) and the post-2009 degraded regime (`28%` sat), modulated by stochastic AR(1) river-flow/marine-recharge anomalies (`do_ar1_phi = 0.55`, `do_env_sd_pct = 10%`) and spatial correlation (`do_zone_corr = 0.70`). Notice how wet summers like 2025/26 (>830 mm Strahan rainfall) enter naturally through the stochastic hydrological recharge anomaly even when `mhop_offset_tpd` is high!
- **Stage-asymmetric hypoxia response:** Benthic eggs (`do_egg_half_surv_pct = 32%`) cannot swim out of hypoxic bottom sediments (>15 m) and therefore translate multi-year DO oscillations directly into the **pulse recruitment** documented by `Woolley et al. (2026)`. Mobile adults (`do_adult_half_surv_pct = 18%`) buffer moderate chronic hypoxia (`Morash et al., 2020`) and redistribute across zones, suffering acute excess mortality (`catastrophe_adult_mort = 0.25`) mainly during prolonged multi-week warm-water/uplift events (`2019` prototype).

---

## 5. Pattern-Oriented Hindcast Validation Targets (2014–2025)

Before running forward policy projections, the baseline mechanistic model (initialised at `2014` with `N0 = 3,177` free-swimming skates and driven by observed 2014–2025 DO depression, the 2019 dual catastrophe event, post-2021 environmental DO improvement, and the 1 Nov 2024 recreational gillnet ban) will be checked against **four empirical patterns from `Woolley et al. (2026)`**:

| Hindcast Pattern (2014–2025) | Empirical Target | Pass Criterion (No Brute-Force Harvest Tuning) |
|---|---|---|
| **1. Harbour-wide CPUE trajectory** | `-64%` (2021), `-77%` (2022) trough, rebounding to `-35%` (2023), `+23%` (2024), `-12%` (2025) vs. 2014 | Simulated observed-CPUE 95% envelope brackets the 2021–2022 trough and 2023–2025 rebound |
| **2. Juvenile (<600 mm) share** | `18.6%` (2014) → `2.3%` (2021 trough) → `25.0%` (2022 pulse) → `20%` (2023) → `11%` (2024) → `7.7%` (2025) | Model reproduces severe post-2019 juvenile suppression followed by pulsed 2020–2022 recruitment |
| **3. Adult median age stability** | Females `7.30` (2014) → `7.58` (2021) → `7.34 yr` (2025); Males `5.55 → 5.62 → 5.51 yr` | Simulated adult median ages remain within `±0.8 yr` of observed sex-specific medians |
| **4. Spatial redistribution** | Rising WHA catch proportion vs. declining Table Head & Swan Basin (2022–2025) | DO-responsive adult movement reproduces higher WHA occupancy during north/central stress |

---

## 6. Candidate Management & Policy Scenarios (2026–2053 & 100 yr)

All production ensembles will use paired common random numbers (`run_pva_ensemble(..., seed_by = TRUE)`) across at least `1,000` replicates (deployed on `deep` / `nectar` if heavy):

| Scenario ID | Ecological / Policy Lever | Decision Purpose |
|---|---|---|
| `S_Grant2023_Parity` | Exact Grant et al. (2023) Combo 2 rates & assumptions | Verification benchmark reproducing & diagnosing the 2023 RAMAS PVA |
| `S0_StatusQuo_2026` | Current post-Nov 2024 gillnet ban, `10.3 t/d` aquaculture demand, `4 t/d` pilot MHOP offset (`eff = 0.75`), warming `+0.55 °C/decade` | Current-policy baseline trajectory |
| `S1_FullMHOP_10t` | Full `10.3 t/d` oxygenation offset (`eff = 0.75`, plus `0.45` wet-year/copiotroph failure stress test) | Evaluates whether mechanical oxygenation alone prevents decline under climate stress |
| `S2_AquacultureCut` | `50%` and `100%` reduction in aquaculture O₂ demand (matching CSIRO No-Farms `-50%` hypoxic volume) | Benchmarks source load reduction vs engineered offsetting |
| `S3_HydroFlow_Mgmt` | Modified Gordon/King environmental flow windows enhancing `<200 m³/s` summer–autumn recharge | Quantifies Hydro Tasmania flow-management leverage |
| `S4_Taroona_Release` | Annual release of `40–80` headstarted age-1 juveniles from IMAS Taroona insurance population | Tests demographic & genetic value of captive supplementation |
| `S5_Bathurst_Transloc` | Experimental founder translocation (e.g., `20–40` juveniles/adults over 3 yr) to Bathurst Harbour | Evaluates risk-spreading outside Macquarie Harbour (NRE Tas CAP Objective 2) |
| `S6_Combined_Portfolio` | Full oxygenation + load cap/reduction + hydro recharge + captive supplementation | Best-case multi-lever recovery portfolio |
| `S7_Climate_ElNino` | Prolonged multi-year heatwave / wet-year recharge failure + doubled catastrophe probability | Stress-tests recovery strategies against extreme climate regimes |

**Decision estimands:** Quasi-extinction probability $P(N_{\text{mature}} < 50)$ at 27 yr (3 IUCN gen) and 100 yr; Expected Minimum Abundance (EMA); 27-yr median & IQR proportional population change; probability of exceeding 2014 (`~3,200`) and pre-2009 benchmarks; and pedigree inbreeding ($F$) / genetic diversity retention.

---

## 7. Explicit Unresolved Biological Uncertainties & Choices for Review (Phase 1 Exit Gate)

The following **10 unresolved uncertainties** materially affect baseline growth rate ($\lambda_{\max}$), hindcast fit, or policy rankings and are flagged for Barry's decision before Phase 2 cross-lab review:

| # | Biological / Structural Choice | Empirical Evidence & Range | Phase 1 Default | Impact on PVA Outcomes |
|---:|---|---|---|---|
| **1** | **Wild annual fecundity (`eggs/mature F/yr`)** | `18` (2 females' standing follicles, Awruch 2021) vs `>180` (~2 eggs/4 d Taroona serial laying, 2024–26) | `24.0` (test `18`, `45`, `90`) | **Very High:** Governs $\lambda_{\max}$ (`1.08–1.25`) and compensatory rebound speed |
| **2** | **Model timestep (`dt`) & egg stage** | Incubation ~7 mo (`31 wk`); `dt = 1 yr` embeds `S_egg` in reproduction; `dt = 0.5 yr` separates seasons & benthic eggs | `dt = 1.0 yr` | **High:** Determines whether seasonal summer heatwaves vs winter hypoxia decouple |
| **3** | **2014 & 2025 absolute abundance anchor** | Bell et al. (2016) `3,177` (`1,827–6,247`); 2021–24 Schnabel `1,602–15,055`; CSIRO NESP 4.25 CKMR pending | `3,177` (test `1,827–6,247`) | **High:** Sets demographic stochasticity, quasi-extinction risk, & fishing harvest fractions |
| **4** | **Carrying capacity (`K`) & density-dependence locus** | Unknown virgin `N`; Grant used `5 × N2014`; benthic habitat `3,455–6,975 ha` | `10,000` free-swimming (`4,500–20,000`), juvenile ceiling/BH | **High:** Controls recovery plateau & strength of compensation after bad years |
| **5** | **Hypoxia dose–response & catastrophe rate** | `Morash 2020` 48 h tolerance at `20%` DO; `Moreno 2020` `44%` 2019 tracked deaths | Smooth logistic (`18%` adult, `32%` egg) + `p_cat = 0.15/yr` | **High:** Threshold vs smooth DO mortality alters MHOP vs farm-cut marginal returns |
| **6** | **Intra-harbour movement mechanism** | Home range `<5–10 km²`, but `2023–25` WHA catch surge implies adult redistribution | Markov `0.10/yr` (test DO-avoidance dispersal) | **Medium–High:** Governs regional refuge buffering & whether CPUE reflects true `N` |
| **7** | **Aquaculture O₂ demand & MHOP efficiency** | `10.3 t/d` IMAS/EPA (2026) vs `4.85 t/d` Wallis (2024); CSIRO copiotroph drawdown + 2025/26 wet-summer sag | `10.3 t/d`, `MHOP eff = 0.75` (test `0.40–1.00`) | **High:** Directly determines whether engineering offsets can substitute for load cuts |
| **8** | **Maximum longevity (`max_age`)** | `10 yr` max observed (`van Werven 2025`, `n=44`); `13 yr` (95% $L_\infty$+20%); `17 yr` (99% $L_\infty$) | `13 yr` (test `10` & `17`) | **Medium:** Alters adult survival buffering across multi-year recruitment failures |
| **9** | **Inbreeding load & sperm storage** | Ancient low diversity (`Weltz 2018`; `Semmens 2026`); multi-male sperm storage observed at Taroona | `B = 0.0` (test `3.14` lethal equiv.) | **Medium:** Matters for small captive-release or Bathurst founder cohorts (`N < 100`) |
| **10** | **Bathurst Harbour inclusion & dispersal** | Functional disappearance (`Moreno 2026`); no coastal records (`disp = 0`) | `N0 = 0`, `disp = 0` (translocation-only) | **Low in baseline / High for policy:** Prevents phantom rescue while enabling refuge planning |

---

## 8. Provisional `OpenPVA v2.4.0` Structural Watch-List

Per repository policy, **zero items are logged in [`docs/openpva-v2.5-backlog.md`](../openpva-v2.5-backlog.md) during Phase 1**; entries will be logged only if Phase 3 runnable models empirically prove generalisable friction. Watch-list areas to test in Phase 3:

1. **Spatially correlated multi-zone environmental trajectories:** Whether `step_environment()` + `spatial_correlation()` / `env_ar1()` ergonomically supports 4 coupled habitat zones with shared hydro drivers and zone-specific offsets without verbose custom `step_process()` boilerplate.
2. **State-dependent / DO-gradient dispersal:** `step_dispersal()` handles Markov transition matrices cleanly, whereas adaptive movement away from hypoxic zones may require a custom `step_process()` prototype.
3. **Sub-annual (`dt < 1`) stage/age progression & egg-capsule latency:** If Phase 2 selects `dt = 0.5 yr`, check how `step_age()` and `life_table_metrics()` behave with fractional `dt` and an explicit 7-month egg cohort.
4. **Observation-model separation (`step_survey`):** Representing size-selective CPUE and genetic CKMR sampling cleanly alongside true population censuses.
5. **Provenance/metadata columns in `rates` tables:** `OpenPVA v2.4.0`'s `.validate_rates_table_one()` treats any non-numeric column outside `(age, age_min, age_max, sex)` as a `by` stratification key rather than metadata (unlike `params` tables, which preserve `unit`, `source`, and `notes` columns cleanly). Consequently, `data/vital-rates.csv` omits a `notes` column (documenting derivation provenance in [`data/README.md`](../../data/README.md)), and this schema asymmetry will be evaluated for `OpenPVA v2.5.0` logging in Phase 3.
