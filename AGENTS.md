# AGENTS.md — maugean-skate-pva

## Mission and dual purpose

This public research repository serves two linked scientific goals for Barry W. Brook (University of Tasmania):

1. **Primary ecological study:** Construct a transparent, reproducible, policy-relevant individual-based Population Viability Analysis (PVA) for the Endangered **Maugean skate (*Zearaja maugeana*)**—representing abstract spatial zones within Macquarie Harbour, potential coastal movement/translocation to Bathurst Harbour, estuarine environmental/dissolved-oxygen regimes, anthropogenic mortality, captive breeding / headstarting, genetics, and monitoring—built strictly from public data.
2. **Real-world stress test for `OpenPVA v2.5.0` ("learning and building by doing"):** Build the skate PVA on top of [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) (`v2.4.0`, docs at https://bwbrook.github.io/OpenPVA/) and use real modelling friction to identify genuine, generalisable engine or authoring gaps for **`OpenPVA v2.5.0`**.

## Complementary roles and boundary with `OpenPVA`

Two separate agent roles divide this work cleanly so neither context window bloats or drifts:

- **You (Maugean Skate Repo Agent — researcher & orchestrator here):**
  - Own this repository (`BWBrook/maugean-skate-pva`) end to end: ingesting and cataloguing the local gitignored `archive/`, conducting a 2023–2026 live literature refresh, building an audited parameter-evidence ledger and conceptual model, coordinating pre- and post-simulation cross-lab reviews (OpenAI Codex / Astra and Anthropic Claude / Fable), prototyping and running the `OpenPVA` skate models, and preparing any downstream policy brief or `living-paper` outputs once Barry triggers them.
  - Operate in **orchestrator mode** when tasks fan out naturally (e.g., launching parallel read-only subagents to catalogue, transcribe, and extract data from `archive/` documents while keeping the main thread focused on synthesis, evidence reconciliation, and modelling judgment).
- **OpenPVA Director (separate continuing adviser session on `BWBrook/OpenPVA`):**
  - Owns `BWBrook/OpenPVA` package architecture, CRAN cleanliness (`NeedsCompilation: no`, `Depends: R (>= 4.1.0)`, base/recommended runtime `Imports` only, zero hidden global mutable state, `82` exports in `v2.4.0`), cross-lab verification, and `v2.5.0` releases.
- **Strict boundary and clean handoff contract:**
  - **Do NOT edit `BWBrook/OpenPVA` directly** from this workspace and never expect species-specific skate code to live inside `OpenPVA`'s package namespace.
  - When `OpenPVA v2.4.0` lacks a feature you need, prototype it locally here as an ordinary custom `OpenPVA::pva_process()` / `step_process()` component in `R/` so your science keeps moving.
  - Whenever a local workaround exposes a **generalisable PVA capability or authoring bottleneck** (useful well beyond Maugean skate), log a crisp entry in [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md) with biological rationale, current `v2.4.0` workaround, a minimal reproducible R example (`reprex`), and priority. Barry and the OpenPVA Director will triage that backlog into **`OpenPVA v2.5.0`**, after which you refactor the skate models cleanly onto `v2.5.0`.

## Three-phase workflow (see `docs/plan.md` for details)

1. **Phase 1 — Archive ingestion, cataloguing & 2023–2026 literature refresh:**
   - Read, catalogue, transcribe, and extract key facts from the local read-only `archive/` folder (using parallel read-only subagents for bulk PDF/document processing so the main context stays crisp).
   - Because `archive/` materials are several years old, run live literature and web research covering **2023–2026 public sources** (IMAS/UTAS, NRE Tas, DCCEEW Conservation Advice / Recovery Plan updates, Macquarie Harbour dissolved-oxygen & oxygenation trials, captive breeding / egg-case hatching outcomes, gillnet closures, acoustic telemetry, eDNA, genetics, and updated abundance trends).
   - Produce one audited **Evidence Dossier** under `docs/evidence/` and machine-readable input tables under `data/` (explicitly distinguishing hard empirical estimates, outdated pre-2023 numbers, expert judgement, and open uncertainties).
2. **Phase 2 — Pre-simulation cross-lab biological & structural review:**
   - Before running heavy simulations, obtain independent adversarial reviews from **Astra (OpenAI Codex)** and **Fable (Anthropic Claude)** on the Evidence Dossier, parameter ranges, and conceptual lifecycle/spatial design (checking elasmobranch timing, egg-case/gestation dynamics, hypoxia dose–response, zone exchange, hindcast targets, and policy levers).
3. **Phase 3 — Model-by-doing (`OpenPVA v2.4.0` → `v2.5.0`) & policy PVA:**
   - Author the baseline and scenario models using `OpenPVA v2.4.0` (`pva_model() |> step_*()` + `step_process()` prototypes where needed), binding `data/parameter-evidence.csv` directly so literature provenance never drifts from executable parameters.
   - Maintain [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md) as real gaps appear.
   - Once `OpenPVA v2.5.0` lands, refactor onto `v2.5.0`, run full hindcast, management-scenario, and sensitivity ensembles (offloading heavy compute off local control surfaces when needed), and finish with an independent cross-lab scientific audit.

## Getting oriented with `OpenPVA v2.4.0`

- Install the latest release from GitHub (`devtools::install_github("BWBrook/OpenPVA@v2.4.0", build_vignettes = TRUE)` or `remotes::install_github(...)`, pure base R, no compiler needed).
- Before writing models, consult:
  - Online documentation & grouped reference (82 exports): https://bwbrook.github.io/OpenPVA/
  - Model-building cookbook: `vignette("cookbook", package = "OpenPVA")` (or https://bwbrook.github.io/OpenPVA/doc/cookbook.html)
  - Visual workflow walkthrough: `vignette("workflow", package = "OpenPVA")`
  - Agent modelling guide (`docs/for-agents.md` in `BWBrook/OpenPVA`)
- Design `data/parameter-evidence.csv` (`parameter, value, type, unit, source, notes`) and `data/vital-rates.csv` directly in `OpenPVA::pva_model()`-compatible schemas so `describe_model()` and `describe_parameters()` audit literature provenance automatically.

## Scientific, data-governance & public-repository invariants

- **Public data only:** This repository is public from the first commit (MIT for code, CC BY-SA 4.0 for original text, figures, and derived tables).
- **`archive/` is gitignored and read-only:** Never commit files from `archive/`, third-party copyrighted PDFs, verbatim copyrighted text dumps, unpublished partner data without permission, or sensitive live site coordinates. Commit only properly attributed, derived public tables, citations, and original synthesis.
- **No black-box PVA results:** Every runnable model must verify strict cohort accounting (`all(summarise_accounting(res)$reconciled)`), deterministic `life_table_metrics()` sanity checks where applicable, visual lifecycle inspection (`plot(model)` / `describe_model(model)`), fixed-seed reproducibility across serial/parallel runs, and honest Monte Carlo standard errors / structural uncertainty bounds.
- **Not prematurely paper-shaped:** Default to clean scientific evidence, code, tables, and technical reports until Barry explicitly triggers a manuscript or policy brief (`living-paper`).
- **Pre-push hygiene:** Keep regenerable simulation outputs (`> ~1 MB`) in gitignored `outputs/` or `local/`. Before every push, verify zero local home paths or internal hostnames/IPs appear in tracked files and run:
  ```sh
  GIT_CONFIG_GLOBAL=/dev/null gitleaks protect --staged --no-banner
  ```
- **Keep `STATE.md` current:** Update [`STATE.md`](STATE.md) at meaningful phase transitions so Barry and the OpenPVA Director always see exact progress, verified artefacts, open biological questions, and current `v2.5` backlog status.
