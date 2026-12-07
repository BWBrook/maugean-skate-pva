# Research & Execution Plan — Maugean Skate (*Zearaja maugeana*) PVA

This document details the three-phase workflow agreed on 7 December 2026 for building a rigorous, public-data conservation PVA for the Maugean skate while stress-testing [`OpenPVA v2.4.0`](https://bwbrook.github.io/OpenPVA/) to inform **`OpenPVA v2.5.0`**.

---

## Architecture of the collaboration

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

### Step 3A — Baseline prototype in `OpenPVA v2.4.0`
- Build the baseline skate lifecycle cleanly in `OpenPVA v2.4.0` using `pva_model() |> step_*()` directly against `data/parameter-evidence.csv` and `data/vital-rates.csv`, using `step_process()` for any mechanism `v2.4.0` cannot express natively.
- Verify every prototype immediately:
  - Visual & provenance audit (`plot(model)`, `describe_model(model)`, `describe_parameters(model)`);
  - Strict cohort accounting (`all(summarise_accounting(res)$reconciled)`);
  - Deterministic growth sanity check (`life_table_metrics()`) under baseline benign conditions;
  - Exact seed reproducibility across serial and parallel backends.
- Record every genuine, generalisable engine/authoring limitation in [`docs/openpva-v2.5-backlog.md`](openpva-v2.5-backlog.md).

### Step 3B — Handoff to `OpenPVA Director` for `OpenPVA v2.5.0`
- Once the working skate prototype proves which features are genuinely generalisable and high-leverage (not speculative!), hand the curated backlog in `docs/openpva-v2.5-backlog.md` to Barry and the **OpenPVA Director**.
- The Director oversees `OpenPVA v2.5.0` implementation, cross-lab verification, CI, and release on `BWBrook/OpenPVA`.

### Step 3C — Production scenarios, sensitivity & final cross-lab audit
- Refactor the skate PVA cleanly onto `OpenPVA v2.5.0` (dropping obsolete local workarounds).
- Run hindcast diagnostics, paired conservation management scenarios (`run_pva_ensemble(..., seed_by = TRUE)` / structural model ensembles), and structured sensitivity analyses (offloading heavy ensembles to remote compute in detachable `tmux` sessions when exceeding local interactive budgets).
- Complete an independent cross-lab audit (Astra + Fable) of code, numerical outputs, and biological interpretation before drafting any policy brief or manuscript (`living-paper`) if Barry triggers one.
