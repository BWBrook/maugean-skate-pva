# Project State — Maugean Skate (*Zearaja maugeana*) PVA

Updated: 14 December 2026, Australia/Hobart. **Phase 3A complete: `OpenPVA v2.4.0` (`4ae7f58`) verified (`12/12` `V0` checks PASS), annual + seasonal capsule prototypes working with all five independent-adviser corrections, lifecycle diagrams rendered, and empirical `OpenPVA v2.5.0` friction logged.**

- **Repository:** `BWBrook/maugean-skate-pva` (public, MIT code / CC BY-SA 4.0 content, public data only)
- **Target PVA engine:** [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`, Zenodo DOI `10.5281/zenodo.24822173`) → feeding 5 empirically verified gaps into `OpenPVA v2.5.0`
- **Local source archive:** 19 files in gitignored `archive/` (untouched, read-only, fully catalogued in `docs/evidence/archive-catalogue.csv`)
- **`OpenPVA v2.5.0` backlog (`docs/openpva-v2.5-backlog.md`):** **5 empirically proved items logged** (`V25-01`–`V25-05`) with tested `<25`-line R reprexes

## Phase tracker

| Phase | Scope | Status | Key outputs |
|---|---|---|---|
| **Phase 0** | Public repo creation & scaffold (`AGENTS.md`, `docs/plan.md`, `docs/openpva-v2.5-backlog.md`, gitignored `archive/`) | **Complete (7 Dec 2026)** | Repo scaffold live on `origin/main` |
| **Phase 1** | Catalogue & extract `archive/` (parallel subagents) + 2023–2026 live literature refresh + Grant et al. (2023) audit → audited Evidence Dossier | **Complete (7 Dec 2026)** | [`docs/evidence/archive-catalogue.csv`](docs/evidence/archive-catalogue.csv), [`docs/evidence/literature-2023-2026.md`](docs/evidence/literature-2023-2026.md), [`data/parameter-evidence.csv`](data/parameter-evidence.csv), [`data/vital-rates.csv`](data/vital-rates.csv) |
| **Phase 2** | Blind cross-lab review (`gpt-6.3-astra` + `claude-fable-5-2`) of biology, parameter bounds & conceptual model → reconciled v1 simulation blueprint | **Complete (14 Dec 2026)** | [`docs/evidence/phase2-cross-lab-review.md`](docs/evidence/phase2-cross-lab-review.md), locked [`docs/evidence/conceptual-model.md`](docs/evidence/conceptual-model.md), updated `data/` tables (`59` params, `15` rate cols) |
| **Phase 3A** | `V0` verification (`T01–T12`), all 5 adviser corrections, annual + seasonal prototypes in `OpenPVA v2.4.0` (`4ae7f58`), lifecycle diagrams & `v2.5.0` friction log | **Complete (14 Dec 2026)** | [`R/`](R/), [`scripts/run_v0_verification.R`](scripts/run_v0_verification.R), [`docs/evidence/v0-verification-report.md`](docs/evidence/v0-verification-report.md), [`docs/figures/`](docs/figures/), [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md) |
| **Phase 3B+** | `O1–O4` harbour physics, `V1` hindcast (`H0–HX`), `V2–V3` rank-robustness & simpler management comparisons (VoI `V4` held until core rankings are credible) | **Next (awaiting Barry's review)** | Production ensemble scripts (`deep`), hindcast diagnostics & management comparison tables |

## Phase 3A highlights

- **All 12 `V0` tests passed (`12/12`):** Exact matrix & Grant (2023) parity (`T02–T03`); corrected dual-clock parity (`0-mo` $0.10152$ vs `7-mo` renewal $0.09317$, realized IBM $0.10152$ & $0.09441$, `T04`); gravity detailed-balance `55/25/20` stationary dispersal & semigroup (`T05`); matched-`C` archetypes `A/B/C` with exact $J_C = 0.082155$ (`T06`); age-0 neonate vs proportional `0..3` allocation confirming both rank reversal and elimination (`T07`); competing-risks excess catastrophe mortality `0.2078/0.3776/0.4499` (`T08`); 7-mo capsule timing & 100% dam-removal independence (`T09`); strict cohort reconciliation (`T10`); Bathurst isolation & observation invariance (`T11`); and null CRN + `workers=1 vs 2` bit-identical parity + lifecycle PNGs (`T12`).
- **Scope guard maintained:** No VoI (`EVPI`/`EVSI`) or adaptive controller code added in `V0`; `OpenPVA` source untouched.

## Next action

Barry reviews [`docs/evidence/v0-verification-report.md`](docs/evidence/v0-verification-report.md), lifecycle diagrams, and [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md), then gives the green light for **Phase 3B (`O1–O4` environmental drivers, `V1` historical reconstruction, and core management comparisons)**.
