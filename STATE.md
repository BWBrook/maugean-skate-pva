# Project State — Maugean Skate (*Zearaja maugeana*) PVA

Updated: 7 December 2026, Australia/Hobart. **Phase 0 complete: public repository scaffolded and ready for Phase 1 kickoff (archive ingestion & 2023–2026 literature refresh).**

- **Repository:** `BWBrook/maugean-skate-pva` (public, MIT code / CC BY-SA 4.0 content, public data only)
- **Target PVA engine:** [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) `v2.4.0` (Zenodo DOI `10.5281/zenodo.24822173`; online docs https://bwbrook.github.io/OpenPVA/) → feeding empirically proved gaps into `OpenPVA v2.5.0`
- **Local source archive:** Present in gitignored `archive/` (untouched during scaffolding; ready for Phase 1 repo-agent & subagent ingestion)

## Phase tracker

| Phase | Scope | Status | Key outputs |
|---|---|---|---|
| **Phase 0** | Public repo creation & scaffold (`AGENTS.md`, `docs/plan.md`, `docs/openpva-v2.5-backlog.md`, gitignored `archive/`) | **Complete (7 Dec 2026)** | Repo scaffold live on `origin/main` |
| **Phase 1** | Catalogue & extract `archive/` (parallel subagents) + 2023–2026 live literature refresh → audited Evidence Dossier | **Next** | `docs/evidence/archive-catalogue.csv`, `docs/evidence/literature-2023-2026.md`, `data/parameter-evidence.csv`, `data/vital-rates.csv`, `docs/evidence/conceptual-model.md` |
| **Phase 2** | Pre-simulation cross-lab review (Astra + Fable) of biology, parameter bounds & conceptual model | Pending | Reviewed `conceptual-model.md` & locked v1 simulation design |
| **Phase 3** | Model-by-doing in `OpenPVA v2.4.0` → `OpenPVA v2.5.0` friction loop → policy scenarios, hindcast, sensitivity & final audit | Pending | `R/`, `scripts/`, `docs/openpva-v2.5-backlog.md`, verified policy PVA outputs |

## Next action

Open a fresh dedicated **Maugean Skate Repo Agent** session in this repository to execute **Phase 1**: inventory and catalogue `archive/` via parallel read-only subagents, run the 2023–2026 public literature refresh, and produce the Phase 1 Evidence Dossier for Barry's review.
