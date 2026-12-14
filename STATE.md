# Project State — Maugean Skate (*Zearaja maugeana*) PVA

Updated: 14 December 2026, Australia/Hobart. **Phase 3B complete: `V0.1` corrective pass (`18/18` checks PASS), native monthly egg-stage comparison, decoupled exogenous CRN tapes, `O1–O4` harbour physics, `V1` historical data & CKMR lock assembled, and `OpenPVA v2.5.0` backlog reassessed.**

- **Repository:** `BWBrook/maugean-skate-pva` (public, MIT code / CC BY-SA 4.0 content, public data only)
- **Target PVA engine:** [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`, Zenodo DOI `10.5281/zenodo.24822173`)
- **Local source archive:** 19 files in gitignored `archive/` (untouched, read-only, catalogued in `docs/evidence/archive-catalogue.csv`)
- **`OpenPVA v2.5.0` backlog (`docs/openpva-v2.5-backlog.md`):** Reassessed in Phase 3B — `4` active items (`V25-01` reframed `medium`, `V25-02` downgraded `low–medium`, `V25-04` `low`, `V25-05` `medium` + `step_assign()` `role`) and `1` closed (`V25-03` retain `v2.4.0` safeguard)

## Phase tracker

| Phase | Scope | Status | Key outputs |
|---|---|---|---|
| **Phase 0** | Public repo creation & scaffold (`AGENTS.md`, `docs/plan.md`, `docs/openpva-v2.5-backlog.md`, gitignored `archive/`) | **Complete (7 Dec 2026)** | Repo scaffold live on `origin/main` |
| **Phase 1** | Catalogue & extract `archive/` (parallel subagents) + 2023–2026 live literature refresh + Grant et al. (2023) audit → audited Evidence Dossier | **Complete (7 Dec 2026)** | [`docs/evidence/archive-catalogue.csv`](docs/evidence/archive-catalogue.csv), [`docs/evidence/literature-2023-2026.md`](docs/evidence/literature-2023-2026.md), [`data/parameter-evidence.csv`](data/parameter-evidence.csv), [`data/vital-rates.csv`](data/vital-rates.csv) |
| **Phase 2** | Blind cross-lab review (`gpt-6.3-astra` + `claude-fable-5-2`) of biology, parameter bounds & conceptual model → reconciled v1 simulation blueprint | **Complete (14 Dec 2026)** | [`docs/evidence/phase2-cross-lab-review.md`](docs/evidence/phase2-cross-lab-review.md), locked [`docs/evidence/conceptual-model.md`](docs/evidence/conceptual-model.md), `59` params, `15` rate cols |
| **Phase 3A** | `V0` verification (`T01–T12`), 5 adviser corrections, annual + seasonal prototypes in `OpenPVA v2.4.0` (`4ae7f58`) | **Complete (14 Dec 2026)** | Initial `V0` codebase, lifecycle PNGs & backlog baseline |
| **Phase 3B** | `V0.1` fixes (`T13–T15`), native egg stage (`T16`), decoupled CRN tapes, `O1–O4` harbour physics (`T17`), `V1` historical CSVs & CKMR lock (`T18`), backlog reassessment & plan reconciliation | **Complete (14 Dec 2026)** | [`R/`](R/), [`data/historical-*.csv`](data/README.md), [`docs/evidence/v0-verification-report.md`](docs/evidence/v0-verification-report.md), [`docs/evidence/v1-historical-data.md`](docs/evidence/v1-historical-data.md), [`docs/evidence/ckmr-preregistration-lock.md`](docs/evidence/ckmr-preregistration-lock.md), [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md) |
| **Phase 3C** | `V1` hindcast competition (`H0–HX`), `OpenPVA v2.5.0` handoff (if triggered), and `V2–V3` core management comparisons | **Next (awaiting Barry's review)** | Hindcast fits, CKMR pre-registered predictions & structural policy comparison ensembles |
| **Phase 3D** | `V4–V5` Value of Information (`EVPI`, `EVSI`), pedigree/genetics & final cross-lab audit | **Planned** | VoI analyses, genetics diagnostics & independent cross-lab audit |

## Phase 3B verification highlights (`18 / 18` PASS)

- **`V0.1` fixes verified (`T13–T15`):** All active parameters propagate cleanly from both `bundle$params` and `overrides` before building schedules/dispersal/initial states with zero silent $J$ compensation (`H: 0.550 -> 0.568` leaves `J = 0.168045` untouched); independent capsule event accounting catches a simulated `200`-capsule deletion (`residual = -200`) and applies catastrophe mortality across all incubation ages & depth strata; shared exogenous CRN tapes keep `300/300` catastrophe flags bit-identical across diverging management actions (`A0`, `A7`, `H65`).
- **Break-even $\Delta H^*$ & native comparison (`T07`, `T16`):** Exact break-even formula $\Delta H^* = (40 \times 0.70)/(100 \times 0.85 \times E \times S_0)$ verified (`2.285 / 1.458 / 2.285 / 1.121 / 1.869 pp`; Archetype C neo IBM contrast explicitly flagged unresolved within 95% MC CI). Native `OpenPVA::life_table_metrics()` matches both `dt` benchmarks to `~1e-14`, and native `stage = "egg"` retains `100%` of `mother_id` after dam removal and runs `pedigree = TRUE` natively at `~2.0×` the non-pedigree runtime of global capsules (`24.66 s` vs `12.07 s` over `30` runs × `10` yr).
- **`O1–O4` & `V1` data (`T17–T18`):** All 106 mass-conservation, zero-injection, deep-plume-only `O2–O4`, sediment-lag, flow-volume conservation, and non-double-counting checks pass; public historical observations (`6` yr), auxiliary constraints (`12` rows with `3` locked `NA` CKMR targets), and semi-annual `2005–2025` forcing (`42` rows) validated.

## Next action

Barry reviews [`docs/evidence/v0-verification-report.md`](docs/evidence/v0-verification-report.md), [`docs/evidence/v1-historical-data.md`](docs/evidence/v1-historical-data.md), and the reassessed [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md), then gives the green light for **Phase 3C (`V1` hindcast model competition & core management comparisons)**.
