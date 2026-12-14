# Project State — Maugean Skate (*Zearaja maugeana*) PVA

Updated: 14 December 2026, Australia/Hobart. **Phase 2 complete: cross-lab adversarial review (`gpt-6.3-astra` & `claude-fable-5-2`) reconciled and v1 simulation design locked for Phase 3 (`V0` verification & prototyping).**

- **Repository:** `BWBrook/maugean-skate-pva` (public, MIT code / CC BY-SA 4.0 content, public data only)
- **Target PVA engine:** [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) `v2.4.0` (Zenodo DOI `10.5281/zenodo.24822173`; online docs https://bwbrook.github.io/OpenPVA/) → feeding empirically proved gaps into `OpenPVA v2.5.0`
- **Local source archive:** 19 files in gitignored `archive/` (untouched, read-only, fully catalogued in `docs/evidence/archive-catalogue.csv`)
- **`OpenPVA v2.5.0` backlog (`docs/openpva-v2.5-backlog.md`):** 0 items logged (awaiting Phase 3 `V0` empirical prototyping)

## Phase tracker

| Phase | Scope | Status | Key outputs |
|---|---|---|---|
| **Phase 0** | Public repo creation & scaffold (`AGENTS.md`, `docs/plan.md`, `docs/openpva-v2.5-backlog.md`, gitignored `archive/`) | **Complete (7 Dec 2026)** | Repo scaffold live on `origin/main` |
| **Phase 1** | Catalogue & extract `archive/` (parallel subagents) + 2023–2026 live literature refresh + Grant et al. (2023) audit → audited Evidence Dossier | **Complete (7 Dec 2026)** | [`docs/evidence/archive-catalogue.csv`](docs/evidence/archive-catalogue.csv), [`docs/evidence/literature-2023-2026.md`](docs/evidence/literature-2023-2026.md), [`data/parameter-evidence.csv`](data/parameter-evidence.csv), [`data/vital-rates.csv`](data/vital-rates.csv) |
| **Phase 2** | Blind cross-lab review (`gpt-6.3-astra` + `claude-fable-5-2`) of biology, parameter bounds & conceptual model → reconciled v1 simulation blueprint | **Complete (14 Dec 2026)** | [`docs/evidence/phase2-cross-lab-review.md`](docs/evidence/phase2-cross-lab-review.md), locked [`docs/evidence/conceptual-model.md`](docs/evidence/conceptual-model.md), updated `data/` tables (`59` params, `15` rate cols) |
| **Phase 3** | Model-by-doing in `OpenPVA v2.4.0` (`V0–V5` verification, hindcast, rank-robustness & VoI) → `OpenPVA v2.5.0` friction loop → final cross-lab audit | **Next (awaiting Barry's green light)** | `R/`, `scripts/`, `docs/openpva-v2.5-backlog.md`, verified policy PVA outputs |

## Phase 2 reconciliation highlights

- **Central scientific question locked:** Rank-robustness of management actions (`A0–A17`, Pareto frontiers, minimax regret, ranking-reversal boundaries) and **active-adaptive management / Value of Information** (`EVPI`, `EVSI`), with absolute extinction probabilities reported strictly conditionally by structural model.
- **Eight cross-lab convergences resolved:** Replaced scalar oxygen offset with **`O1–O4`** + depth strata (`0–5 m`, `5–15 m`, `>15 m`) + shallow/deep egg habitat weights; locked dual clocks (**annual `dt = 1 yr` 1 Nov benchmark** + **seasonal `dt = 0.5 yr` / monthly 7-month capsule alternative**); replaced uncoupled sweeps with **joint recruitment manifold $C = \pi b E H J$** (`A/B/C` matched-$C$ archetypes + Taroona `E × H <= 40` bound); fixed `b = 0.85` / `p_mature_hazard` / uncapped `s13` wiring; added **`H0–HX`** competing monitoring hypotheses + smooth `g(L)` selectivity + `N0` estimand branch; switched catastrophes to hazard scale; added 4 inbreeding branches **`G0–G3`** (`OpenPVA` haploid slope $\beta \in \{0, 1.57, 3.145, 6.0\}$ for $2B \in \{0, 3.14, 6.29, 12.0\}$) + **`M0–M2`** sperm storage; zeroed Bathurst natural bounds (`0.00`) + added unknown-cause persistence branch.
- **Provisional Phase 1 defaults preserved:** All 43 original defaults in `data/parameter-evidence.csv` remain intact as provisional reference cases, supplemented by 16 Phase 2 structural/observation/genetics parameters (`59` total).

## Next action

Barry reviews [`docs/evidence/phase2-cross-lab-review.md`](docs/evidence/phase2-cross-lab-review.md) and the locked [`docs/evidence/conceptual-model.md`](docs/evidence/conceptual-model.md), then gives the green light for **Phase 3 (`V0` 15 acceptance tests & `OpenPVA v2.4.0` annual + seasonal prototyping)**.
