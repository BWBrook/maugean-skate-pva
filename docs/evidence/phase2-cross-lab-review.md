# Phase 2 Independent Cross-Lab Review & Reconciliation — Maugean Skate (*Zearaja maugeana*) PVA

*Date: 14 December 2026*  
*Reviewers: **Astra** (`gpt-6.3-astra`, OpenAI Codex, `max` reasoning effort) and **Fable** (`claude-fable-5-2`, Anthropic Claude)*  
*Reconciliation & Locked v1 Blueprint: [`docs/evidence/conceptual-model.md`](conceptual-model.md)*

---

## 1. Provenance & Blind Review Protocol

On 14 December 2026, an identical, self-contained adversarial review brief was issued blindly and independently to two frontier model families in strictly read-only mode:

1. **Astra (OpenAI Codex, `gpt-6.3-astra`, `max` reasoning effort):** Read-only sandbox over the 10 public tracked repository files (`AGENTS.md`, `STATE.md`, `docs/plan.md`, `docs/evidence/*`, `data/*`, `docs/openpva-v2.5-backlog.md`), with zero access to `archive/`, zero web searches, and zero edits.
2. **Fable (Anthropic Claude, `claude-fable-5-2`):** Read-only CLI inspection (`Read,Grep,Glob`) of the exact same 10 public tracked files, with zero access to `archive/` and zero edits.

Both reviewers evaluated the Phase 1 Evidence Dossier and design against the Principal Investigator's (Barry W. Brook) binding Phase 2 mandate:
- Frame the central scientific question around **robustness of management rankings** (and **active-adaptive management / Value of Information**) across competing biological, environmental, and observation models, treating absolute extinction probabilities strictly as conditional diagnostics;
- Retain Phase 1 numerical defaults in `data/` as provisional reference cases;
- Prioritise joint uncertainty in fecundity, embryo survival, and juvenile survival; seasonal exposure and egg habitat; catchability vs. abundance with competing explanations for the 2014–2025 IMAS monitoring series; alternative oxygenation response models; `10 / 13 / 17 yr` longevity alternatives; zero natural Bathurst Harbour rescue; and optional pedigree/inbreeding depression where low historical diversity makes purging plausible without establishing `B = 0`.

**Verdict from both labs:** Neither reviewer approved locking the Phase 1 blueprint directly for production simulation; both granted **conditional approval for Phase 3 prototyping once P0 structural flaws and internal inconsistencies are resolved**.

---

## 2. Eight Independent Cross-Lab Convergences

Without seeing each other's outputs, **both** Astra and Fable independently identified the exact same eight critical defects or missing mechanisms in the Phase 1 design:

| # | Convergent Finding (Caught Blindly by Both Labs) | Consequence if Left Unfixed | Phase 2 Resolution |
|---|---|---|---|
| **1** | **Scalar oxygenation equation algebraically pre-decides rankings:** With `D_net = D_farm - eff * O`, full `10.3 t/d` MHOP beats a farm load cut `c` whenever `eff > c` (`0.75 > 0.50`) regardless of skate biology, and `4.85 - 10.3*0.75 < 0` pushes DO artificially above pre-2009 levels. | Turns the study's central policy trade-off into an arithmetic identity. | Replaced single equation with the **`O1–O4` response hierarchy**, farm attributable fraction $\alpha \in [0.3, 1.0]$, separated nominal/retained/habitat-reaching $\text{O}_2$, and distinct accounting boundaries (`10.3` vs. `4.85 t/d`). |
| **2** | **Vertical DO gradient & uncertain egg depths:** Dominant harbour DO structure is vertical (`5–15 m` preferred skate depth vs. `>15 m` deep water), and egg depths span `2–52 m` / `5–30 m` rather than strictly `>15 m`. | Deep-water `~30 m` oxygenation (`2 km` radial, `5–10 m` vertical plume) could improve deep DO while missing egg/adult habitats. | Added **3 depth strata** (`0–5 m`, `5–15 m`, `>15 m`) inside each Macquarie Harbour zone plus competing **shallow- vs. deep-weighted egg-depth distributions**. |
| **3** | **Internal demographic wiring bugs in Phase 1 tables:** (a) `breeding_prob_baseline = 0.85` was omitted from `life_table_metrics()` (`λ = 1.13512` vs. operational `1.10685`); (b) `24` and `0.55` were hard-coded into `vital-rates.csv`; (c) `p_mature` must be an irreversible state transition $h_a = (p_a - p_{a-1})/(1 - p_{a-1})$; (d) `van Werven` VBGF inverted at `TL50` gives `A50 = 5.27 yr (F)` and `5.40 yr (M)` (refuting unverified earlier male maturity); (e) `grant2023_p_surv = 0` at age 13 shifted Grant parity to `1.25235` unless uncapped `s13` is kept for fertility. | Invalidated verification benchmarks and broke parameter-override sensitivity analysis. | Verified both analytical benchmarks (`1.13512` & `1.10685`), added `p_surv_uncapped`, `grant2023_p_surv_uncapped`, `p_mature_hazard`, `p_mature_vbgf`, and `hatchlings_operational` to `vital-rates.csv`, and mandated dynamic rate generation in Phase 3. |
| **4** | **Uncoupled early-life sweeps vs. joint recruitment manifold:** Varying fecundity, egg survival, and juvenile survival independently yields implausible `λ > 1.5`, whereas matching `C = π b E H J` (`J = Π S_a`, ref `0.168045`, `C = 0.94273`) reveals a **management-ranking reversal** proved quantitatively by Astra (`E=24, J=0.168` vs. `E=45, J=0.090` at identical `λ = 1.10685, R0 = 1.97429` flips `+1.8 pp` egg survival [`+3.085`] vs. `40` age-1 releases [`+3.916 → +2.500`]). Also, `10/13/17 yr` `M_CY` coupling alters juvenile survival more than adult lifespan. | Obscured true trade-offs between habitat/egg interventions and captive headstarting, and conflated longevity buffering with all-ages survival. | Adopted **joint recruitment manifold `C = π b E H J`** (3 matched-$C$ archetypes `A/B/C` + uncertain-$C$ LHS draws, constrained by `E × H ≤ ~40` Taroona cap), and separated longevity **cap-only** vs. **mortality-updated** vs. **`λ`-anchored** contrasts. |
| **5** | **Undefined `N0 = 3,177` state variable & broken `0.20` selectivity:** Bell et al.'s (2016) gillnet-derived `3,177` may represent gear-vulnerable skates rather than all ages `0+` (which would imply `17,000–28,000` total skates > `K = 10,000`), and a flat `0.20` selectivity predicts `~57%` `<600 mm` juveniles in 2014 catches vs. `18.6%` observed. | Distorted density dependence, harvest/release fractions, and juvenile hindcast fit. | Added explicit **`N0` estimand branch** (`all free-swimming 0+` vs. `gear-vulnerable`) and replaced flat `0.20` with smooth length-based `g(L)` selectivity (retaining `0.20` as benchmark). |
| **6** | **Overinterpreted 2014–2025 hindcast & observation artefacts:** `5.25×` 2-yr CPUE jump (`0.04 → 0.21`) exceeds `λ_max²`; symmetric Markov dispersal (`0.10`) relaxes `55/25/20` toward `33/33/33` creating a fake WHA surge without DO; `N/m/hr` vs. `N/net/hr` 50× unit inconsistency; non-independent VBGF median ages; possible selectivity truncation in "2009 step-down"; missing public 2014–2025 forcing table. | Would falsely reject valid hypotheses or pass Pattern 4 via a Markov stationary artefact. | Locked competing hypotheses **`H0, HE, HJ, HA, HM, HQ, HX` (+ cohort resonance & 2024 window)**, calibrated null dispersal to preserve `55/25/20`, introduced a **conditional historical reconstruction + pre-registered CKMR test**, and fixed CPUE units. |
| **7** | **Dual clocks, hazard-scale catastrophes & CRN guarantees:** Need true 7-month dated egg capsules (`dt = 0.5 yr` with monthly sub-steps or `dt = 1/12`) benchmarked against `dt = 1 yr` (`|Δr| < 0.002` + `λ = 1.09765` renewal); probability-scale catastrophe multipliers allow `0.44 × 3 = 1.32 > 1`; 2019 `11/25` deaths include `~7/25` expected baseline `M`; `seed_by = TRUE` alone desynchronises demographic RNG streams when `N` diverges. | Introduced probability overflows, double-counted baseline deaths, and noisy paired intervention comparisons. | Locked **hazard-scale catastrophe equation** $p_g = 1 - (1 - p_{\text{adult}})^{k_g}$, separated 2019 `11/25` vs. censored `14/25` sensitivity, mandated **pre-generated shared exogenous CRN tapes**, and codified both clocks + parity gates. |
| **8** | **Genetics, Ryman–Laikre dilution & Bathurst realism:** Rejected "demonstrated purging"; flagged `OpenPVA::inbreeding_multiplier()` haploid vs. diploid `2B` ambiguity (verified directly in R: `exp(-lethal_equivalents * F)` uses haploid slope $\beta = 2B/2$); warned `40–80` Taroona releases from `~1–4` dams dilute wild $N_e$ via Ryman–Laikre; zeroed Bathurst plausible bounds (`0.00`) and flagged missing "unknown extirpation cause persists" + small-$K$ branch. | Could falsely favour supplementation during collapse or treat Bathurst as an artificially pristine, unbounded refuge. | Added **4 inbreeding branches `G0–G3`** (`2B = 0, 3.14, 6.29, 12.0` → $\beta = 0, 1.57, 3.145, 6.0$), **`M0–M2` sperm-storage/multi-paternity branches**, Taroona dam-count & Ryman–Laikre tracking, and `bathurst_extirpation_persists_prob` + `bathurst_k_free_swimming`. |

---

## 3. Nuanced Divergences & Explicit Reconciliation Decisions

1. **Seasonal clock implementation (`dt = 0.5 yr` vs. `dt = 1/12`):**
   - *Fable* specified explicit half-year steps (`dt = 0.5 yr`) splitting 7-month incubation (`3 + 4` months across two half-years + `2` months as hatchling); *Astra* recommended `dt = 0.5 yr` with monthly event sub-stepping (or `dt = 1/12` if simpler in `OpenPVA`).
   - **Decision:** Adopt `dt = 0.5 yr` outer clock (Austral Warm Nov–Apr / Cool May–Oct) with monthly sub-stepping (or clean `dt = 1/12` equivalence verified at Phase 3 `V0`), gated strictly by both the **7-month birthday-laying renewal test (`λ = 1.09765`)** and **benign parity (`|Δr| < 0.002`)**.
2. **Inbreeding load parameterization (`B` vs. `2B`):**
   - *Fable* proposed `B = 0, 3.14, ~6, ~12` (O'Grady et al. 2006 full-lifecycle `2B ≈ 12.29`); *Astra* proposed `G0 = 0`, intermediate, and `3.14` while insisting on verifying `OpenPVA::inbreeding_multiplier()`'s exact formula.
   - **Decision:** Direct inspection of `OpenPVA::inbreeding_multiplier` confirmed `exp(-lethal_equivalents * inbreeding)`, meaning the argument is the **haploid slope $\beta = 2B/2$**. We lock four branches `G0–G3` (`2B = 0, 3.14, 6.29, 12.0` → `β = 0, 1.57, 3.145, 6.0`), with `inbreeding_lethal_equivalents = 0.0` retained as provisional reference and `inbreeding_slope_upper_haploid = 6.00` documented in `data/parameter-evidence.csv`.
3. **Ensemble & screening workflow (`V0–V5`):**
   - *Fable* proposed a 36-model core (`4 O × 3 archetypes × 3 hindcast states`) preceded by a 16-run fractional-factorial screen across 8 factors; *Astra* proposed an 84-structure physical-demographic factorial (`2 clocks × 3 longevities × 4 O × 2 demands × 2 egg depths`, deduplicating `O1`) with staged screening (`V0–V5`) and sequential replicate allocation.
   - **Decision:** Combine both strengths into **`V0–V5`**: `V0` 15 acceptance tests → `V1` hindcast competition → `V2` fractional-factorial + deterministic rank-flip screening across all axes (promoting any factor that flips pairwise rankings into the core) → `V3` full core + LHS parametric draws + sequential batch allocation → `V4` MSE/VoI → `V5` 100-yr + genetics.
4. **Action portfolio & cost/feasibility accounting:**
   - *Astra* proposed 15 cleanly separated arms (`A0–A14`); *Fable* added dose-response levels, wild egg rescue, passive/active trigger policies, and an explicit cost/feasibility proxy so `S6` cannot win trivially.
   - **Decision:** Lock **`A0–A17`** (separating climate states and `S_Grant2023_Parity` verification out of the action list), reporting ecological **Pareto frontiers** and **break-even cost/efficiency thresholds** until comparable dollar costs are available.
5. **Preserving Phase 1 numerical defaults:**
   - Per Barry's Phase 2 instruction, all 43 Phase 1 parameter values in `data/parameter-evidence.csv` remain unchanged (only setting `init_share_bathurst` and `disp_coastal_bathurst` bounds to `[0, 0]`, `egg_hatch_surv_hypoxic_floor` min to `0`, and fixing overstated `evidence_tier` tags), while adding 16 Phase 2 parameters and expanded verification columns in `data/vital-rates.csv`.

---

## 4. Consolidated Revision Disposition Matrix

| Source Priority & Item | Target Artefact | Resolution Status |
|---|---|---|
| **P0:** Replace single linear `D_net` equation with `O1–O4` + $\alpha$ + demand boundaries | `conceptual-model.md` §5; `parameter-evidence.csv` | **Resolved** |
| **P0:** Add 3 depth strata + competing egg-depth distributions | `conceptual-model.md` §4–5; `parameter-evidence.csv` | **Resolved** |
| **P0:** Resolve `b = 0.85` vs. `1.0`, hard-coded `24 × 0.55`, irreversible `p_mature`, VBGF `A50`, uncapped `s13` | `conceptual-model.md` §2–3; `vital-rates.csv`; `data/README.md` | **Resolved (all 5 verified in R)** |
| **P0:** Joint `(C, E, H, J)` manifold & matched-$C$ archetypes `A/B/C` + longevity contrasts | `conceptual-model.md` §3; `parameter-evidence.csv` | **Resolved** |
| **P0:** Clarify `N0 = 3,177` (total vs. vulnerable) & replace flat `0.20` selectivity with smooth `g(L)` | `conceptual-model.md` §6; `parameter-evidence.csv` | **Resolved** |
| **P0:** Fix symmetric dispersal `33/33/33` artefact; lock `H0..HX` + pre-registered CKMR hindcast | `conceptual-model.md` §4, §6 | **Resolved** |
| **P0:** Separate actions (`A0–A17`), climate states, adaptive policies, Pareto/VoI estimands | `conceptual-model.md` §7 | **Resolved** |
| **P1:** Zero Bathurst bounds, add `unknown cause persists` + `B` up to `2B=12` (`β=6.0`) + sperm storage | `conceptual-model.md` §8; `parameter-evidence.csv` | **Resolved** |
| **P1:** Fix overstated `evidence_tier` labels; document P&W formula and `inbreeding_multiplier` slope | `parameter-evidence.csv`; `data/README.md` | **Resolved** |
| **P1–P2:** Fix CPUE units (`N/net/hr`), remove `archive/` links, reconcile `n=51/110` eggs, soften purging/falsification phrasing, add missing refs | `literature-2023-2026.md`; `STATE.md` | **Resolved** |
| **Phase 3 (`V0–V1`):** Compile public 2014–2025 forcing/catch tables, run 15 `V0` acceptance tests, log proved `OpenPVA v2.5.0` friction | `R/`, `data/`, `scripts/`, `docs/openpva-v2.5-backlog.md` | **Scheduled for Phase 3** |
