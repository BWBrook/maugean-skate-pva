# Maugean Skate (*Zearaja maugeana*) Population Viability Analysis

> **Status:** developed in the open as a working record. This is work in progress: contents may change, and nothing here is peer-reviewed or a formal management assessment unless explicitly stated.

An open, reproducible, individual-based Population Viability Analysis (PVA) for the Endangered **Maugean skate (*Zearaja maugeana*)** in Macquarie Harbour (with exploratory spatial zoning and potential coastal dispersal or translocation to Bathurst Harbour), built strictly from public data using [`OpenPVA`](https://github.com/BWBrook/OpenPVA).

This project serves two linked purposes:

1. **Conservation science & decision analysis:** Synthesise historical and 2023–2026 public evidence on Maugean skate demography, estuarine dissolved-oxygen / environmental dynamics, anthropogenic mortality, captive breeding / headstarting, genetics, and monitoring into an inspectable, falsifiable PVA.
2. **Real-world stress test for `OpenPVA v2.5.0`:** Author the models directly on [`OpenPVA v2.4.0`](https://bwbrook.github.io/OpenPVA/) (`pva_model() |> step_*()` plus custom `step_process()` prototypes where needed) and log empirically verified, generalisable engine or authoring gaps into [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md) to drive `OpenPVA v2.5.0`.

## Research plan

See [`docs/plan.md`](docs/plan.md) for the full three-phase workflow and [`STATE.md`](STATE.md) for live progress:

1. **Phase 1 — Archive ingestion & 2023–2026 literature refresh:** Catalogue and extract data from local source documents (`archive/`, gitignored) and update with 2023–2026 public reports and peer-reviewed literature into an audited Evidence Dossier (`docs/evidence/`).
2. **Phase 2 — Pre-simulation cross-lab biological review:** Independent adversarial critique of the Evidence Dossier, parameter bounds, and conceptual lifecycle/spatial model before heavy simulation.
3. **Phase 3 — Model-by-doing (`OpenPVA v2.4.0` → `v2.5.0`) & policy PVA:** Build, verify (accounting, life-table checks, hindcasts), log `v2.5` gaps, refactor onto `OpenPVA v2.5.0`, run full management-scenario and sensitivity suites, and complete a cross-lab scientific audit.

## Repository layout

- `AGENTS.md`, `STATE.md`: Agent contract, OpenPVA role boundary, and live project status.
- `docs/plan.md`: Detailed three-phase workflow and cross-lab review protocol.
- `docs/openpva-v2.5-backlog.md`: Concrete, reprex-backed feature/friction log flowing to `BWBrook/OpenPVA` (`v2.5.0`).
- `docs/evidence/`: Audited archive catalogue, 2023–2026 literature synthesis, and conceptual model design.
- `data/`: Small, public, properly attributed tabular inputs (`parameter-evidence.csv`, `vital-rates.csv`, time series) compatible with `OpenPVA::pva_model()`.
- `R/`, `scripts/`: Reusable model components, custom `OpenPVA` processes, and reproducible analysis scripts.
- `archive/`, `local/`, `outputs/` *(gitignored)*: Local read-only third-party reference PDFs/documents and bulk regenerable simulation outputs.

## Getting started

Install `OpenPVA` (`v2.4.0+`, pure base R, no compiler required):

```r
devtools::install_github("BWBrook/OpenPVA")
# Include local vignettes (cookbook, workflow, rosetta; requires litedown):
devtools::install_github("BWBrook/OpenPVA", build_vignettes = TRUE)
```

Online documentation and cookbook: https://bwbrook.github.io/OpenPVA/

## Data

All committed inputs under `data/` are derived from public sources with full provenance recorded in `docs/evidence/` and `data/parameter-evidence.csv`. Third-party documents and bulk regenerable outputs are never committed (they stay in gitignored `archive/`, `local/`, or `outputs/`, or are archived separately at milestones).

## How this work is done

Developed by Barry W. Brook (University of Tasmania) with AI collaborators across model families (Google Gemini, OpenAI Codex / GPT-6.2 Astra, and Anthropic Claude / Fable 5.2). Systems, versions, and specific contributions will be recorded explicitly as each phase completes.

## Citation

See [`CITATION.cff`](CITATION.cff). Releases of paper-grade milestones carry a Zenodo DOI.

## Licence

Code is released under the [MIT Licence](LICENSE). Text, figures and data created for this project are released under [CC BY-SA 4.0](LICENSE-CONTENT). Third-party material keeps its own terms where stated.
