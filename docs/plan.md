# Research & Execution Plan — Maugean Skate (*Zearaja maugeana*) PVA

This document details the three-phase workflow agreed on 7 December 2026 for building a rigorous, public-data conservation PVA for the Maugean skate while stress-testing [`OpenPVA v2.4.0`](https://bwbrook.github.io/OpenPVA/) to inform **`OpenPVA v2.5.0`**.

---

## Architecture of the collaboration

On 15 December 2026 Barry transferred implementation leadership from Gemini 4 Neon to OpenAI Codex. Gemini and Anthropic Claude Fable are available for independent scientific advice. Barry retains final review of research outputs.

- **This repository (`BWBrook/maugean-skate-pva`) & its Repo Agent:** Owns the ecological evidence, literature synthesis, conceptual and quantitative skate PVA models, hindcast/scenario analyses, and cross-lab scientific audits.
- **`BWBrook/OpenPVA` & the OpenPVA Director (separate adviser session):** Owns the generic, CRAN-clean, pure-base-R `OpenPVA` package (`NeedsCompilation: no`, `R >= 4.1.0`, base/recommended runtime `Imports`, zero hidden global state).
- **Bridge between the two:** [`docs/openpva-v2.5-backlog.md`](openpva-v2.5-backlog.md). Every time skate modelling exposes a genuinely generalisable limitation or ergonomic paper cut in `OpenPVA v2.4.0`, log a concrete reprex-backed entry there while keeping this study unblocked via local `step_process()` prototypes.

---

## Phase 1 — Archive ingestion, cataloguing & 2023–2026 literature refresh

### Goal
Transform the older local document collection in gitignored `archive/` plus up-to-date **2023–2026 public literature** into one audited, falsifiable **Evidence Dossier** before writing simulation code.

### Recommended orchestration
1. **Inventory `archive/` first (lightweight scan):** List filenames, formats, sizes, dates, and apparent document types in `archive/`, then plan bounded read-only subagent batches to read, summarise, transcribe key tables, and extract quantitative claims (never dumping raw copyrighted text into tracked Git files).
2. **Catalogue every source:** Produce `docs/evidence/archive-catalogue.csv` recording filename, authors/agency, year, scope, key empirical numbers or model assumptions, and whether the information is superseded by post-2022 public reports.
3. **Conduct live 2023–2026 literature & policy refresh:** Search public scientific literature and official Australian/Tasmanian agency publications covering at minimum:
   - Updated abundance, CPUE, acoustic-telemetry, and eDNA status in Macquarie Harbour (and historical/current status in Bathurst Harbour);
   - Elasmobranch life history: age/length at maturity, longevity, sex ratio, egg-case production, incubation duration, juvenile/adult survival, and genetic diversity / effective population size;
   - Estuarine dissolved-oxygen (DO) dynamics, freshwater/river flow and marine-recharge drivers, hypoxia mortality events, and Macquarie Harbour oxygenation trials;
   - Management & recovery interventions: recreational/commercial gillnet closures, aquaculture/DO remediation targets, captive breeding / insurance population & egg-case hatching/headstarting, and potential translocation/dispersal corridors to Bathurst Harbour.
4. **Synthesise Phase 1 deliverables:**
   - `docs/evidence/archive-catalogue.csv` — structured inventory of local `archive/` sources;
   - `docs/evidence/literature-2023-2026.md` — annotated synthesis of post-2022 public literature with verified citations/DOIs/URLs;
   - `data/parameter-evidence.csv` — `OpenPVA::pva_model()`-ready parameter table (`parameter, value, type, unit, source, notes`, plus companion plausible min/max uncertainty bounds);
   - `data/vital-rates.csv` — initial age/stage/sex vital-rate schedule;
   - `docs/evidence/conceptual-model.md` — proposed lifecycle order, spatial zoning (Macquarie Harbour sub-zones + Bathurst Harbour coastal link), environmental/DO driver structure, candidate hindcast targets, management scenarios, and explicit list of unresolved biological assumptions / data gaps.

### Phase 1 exit gate
Barry reviews the Evidence Dossier and open biological choices before Phase 2 review.

---

## Phase 2 — Pre-simulation cross-lab biological & structural review

### Goal
Catch structural ecological flaws, parameter-scale mismatches, or missing management mechanisms *before* building production simulations.

### Protocol
- Provide `docs/evidence/conceptual-model.md`, `docs/evidence/literature-2023-2026.md`, `data/parameter-evidence.csv`, and `data/vital-rates.csv` to independent reviewers across model families (**OpenAI Codex / Astra** and **Anthropic Claude / Fable**).
- Ask each reviewer to challenge:
  1. Elasmobranch life-history representation (annual vs. sub-annual `dt`, egg-case/embryo delay, age vs. size/stage transitions, biennial vs. annual fecundity);
  2. Environmental & hypoxia mortality structure (threshold vs. smooth dose–response, correlation across Macquarie Harbour zones, persistence/catastrophe events);
  3. Spatial abstraction (Macquarie Harbour zone partitioning and Bathurst Harbour coastal dispersal / assisted translocation realism);
  4. Identifiability, hindcast checks, and decision-relevant estimands (extinction/quasi-extinction risk, EMA, genetic retention, recovery thresholds, and sensitivity priorities);
  5. Likely `OpenPVA v2.4.0` structural friction points.
- Reconcile critiques with Barry and lock the v1 simulation design in `docs/evidence/conceptual-model.md`.

---

## Phase 3 — Model-by-doing (`OpenPVA v2.4.0` → `v2.5.0`) & policy PVA

### Phase 3A — `V0` verification & annual/seasonal prototyping (`OpenPVA v2.4.0`)
- Verify the actual `OpenPVA v2.4.0` release commit (`4ae7f58`), build modular annual (`dt = 1 yr`) and seasonal capsule (`dt = 1/12 yr`) baselines directly against `data/parameter-evidence.csv` and `data/vital-rates.csv`, and validate lifecycle diagrams, strict cohort accounting, serial/parallel seed parity, and the five Phase 2/3A mathematical corrections (`T01–T12`).

### Phase 3B — `V0.1` corrective pass, `O1–O4` harbour physics & `V1` historical data assembly
- Tighten parameter propagation (`build_life_schedule()` with zero silent $J$ compensation), independent egg-capsule conservation & incubation-wide catastrophe exposure, decoupled exogenous CRN tapes, and a native monthly egg-stage benchmark (`R/model_seasonal_native.R`).
- Build and mass-conservation-verify `O1–O4` harbour oxygen physics (`R/harbour_physics.R`) and assemble public `V1` historical observation/forcing CSVs plus the CSIRO NESP 4.25 CKMR pre-registration lock (`T13–T18`).
- Reassess empirical friction findings in [`docs/openpva-v2.5-backlog.md`](openpva-v2.5-backlog.md) against the native monthly egg-stage implementation.

### Phase 3C — conditional historical analysis and decisions

- **3C.1 and 3C.1b** recover data, verify observation models, examine synthetic recovery, predictive calibration and power, and obtain independent [methods review](evidence/phase3c-review.md). Preserve the [forecast protocol](evidence/v1-conditional-protocol.md) in Git before empirical fitting.
- **3C.2** fit three survey years and the dated tag record. Commit the forecasts. Score the three later surveys, refit the full history and test assumptions. Commit the [CKMR predictions](evidence/ckmr-preregistration-lock.md) before any external comparison. Independently audit the hindcast and its interpretation.
- **3C.3** assess readiness for V2–V3 across biological and environmental alternatives. [Test transition to the individual model](evidence/v1-handoff/README.md) and require a defensible connection between historical exposure and interventions. Carry structural ambiguity forward explicitly. Keep the [general engine backlog](openpva-v2.5-backlog.md) separate from species code.

**Decision on 15 December 2026.** The [monitoring assessment](evidence/v1-hindcast-report.md), [exposure tests](evidence/v1-oxygen/sensitivity/README.md) and [evidence on egg collections](evidence/v1-oxygen/eggs.md) leave both the observation process and the link from operations to occupied habitat unresolved. Prioritise the [survey effort analysis](evidence/v1-survey-design.md) and the availability of stage-specific depth and search records. Keep prospective rankings on hold and leave the separate [external comparison](evidence/ckmr-preregistration-lock.md) sealed. The [project state](../STATE.md) gives the current decision and next steps.

**3C.4** The [baseline and exposure checks](evidence/baseline/README.md) ran in isolation with OpenPVA 2.4.1. The [original design](evidence/baseline/design.md), [follow-up](evidence/baseline/followup.md) and [additional controls](evidence/baseline/controls.md) distinguish planned and exploratory analyses. Obtain [independent review](evidence/baseline/review.md) before substantial stochastic projections. The 2.4.0 historical analysis remains frozen.

### Phase 3D — `V4–V5` Value of Information, genetics/pedigree diagnostics & final cross-lab audit
- Extend analyses to Value of Information (`EVPI`, `EVSI`), pedigree/inbreeding (`G0–G3`, `M0–M2`), and long-horizon diagnostics once simpler management comparisons are credible.
- Complete independent cross-lab audit (`gpt-6.3-astra` + `claude-fable-5-2`) of code, outputs, and interpretation before drafting any policy brief or manuscript (`living-paper`) if Barry triggers one.
