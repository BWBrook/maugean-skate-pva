# Project State — Maugean Skate (*Zearaja maugeana*) PVA

Updated: 7 December 2026, Australia/Hobart. **Phase 1 complete (awaiting Barry's review before Phase 2 cross-lab critique by Astra and Fable).**

- **Repository:** `BWBrook/maugean-skate-pva` (public, MIT code / CC BY-SA 4.0 content, public data only)
- **Target PVA engine:** [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) `v2.4.0` (Zenodo DOI `10.5281/zenodo.24822173`; online docs https://bwbrook.github.io/OpenPVA/) → feeding empirically proved gaps into `OpenPVA v2.5.0`
- **Local source archive:** 19 files in gitignored `archive/` (untouched, read-only, fully catalogued in `docs/evidence/archive-catalogue.csv`)
- **`OpenPVA v2.5.0` backlog (`docs/openpva-v2.5-backlog.md`):** 0 items logged (awaiting Phase 3 empirical prototyping)

## Phase tracker

| Phase | Scope | Status | Key outputs |
|---|---|---|---|
| **Phase 0** | Public repo creation & scaffold (`AGENTS.md`, `docs/plan.md`, `docs/openpva-v2.5-backlog.md`, gitignored `archive/`) | **Complete (7 Dec 2026)** | Repo scaffold live on `origin/main` |
| **Phase 1** | Catalogue & extract `archive/` (parallel subagents) + 2023–2026 live literature refresh + Grant et al. (2023) audit → audited Evidence Dossier | **Complete (7 Dec 2026)** | [`docs/evidence/archive-catalogue.csv`](docs/evidence/archive-catalogue.csv), [`docs/evidence/literature-2023-2026.md`](docs/evidence/literature-2023-2026.md), [`docs/evidence/conceptual-model.md`](docs/evidence/conceptual-model.md), [`data/parameter-evidence.csv`](data/parameter-evidence.csv), [`data/vital-rates.csv`](data/vital-rates.csv) |
| **Phase 2** | Pre-simulation cross-lab review (Astra + Fable) of biology, parameter bounds & conceptual model | Pending Barry's Phase 1 review | Reviewed `conceptual-model.md` & locked v1 simulation design |
| **Phase 3** | Model-by-doing in `OpenPVA v2.4.0` → `OpenPVA v2.5.0` friction loop → policy scenarios, hindcast, sensitivity & final audit | Pending | `R/`, `scripts/`, `docs/openpva-v2.5-backlog.md`, verified policy PVA outputs |

## Phase 1 summary highlights

- **2023–2026 scientific & policy shifts:** `Woolley et al. (June 2026)` documented a 2023–2025 CPUE rebound (`0.11 → 0.21 → 0.15 N/m/hr`) back to 2014 parity (`0.17`), 2020–2021 cohorts surviving to adulthood, pulse-driven recruitment, and spatial redistribution toward WHA; `van Werven et al. (2025)` validated 2–10 yr growth (`L∞ = 843.53 mm F / 747.47 mm M`); `Moreno et al. (2026)` confirmed Bathurst Harbour functional disappearance; IMAS Taroona achieved >400 captive eggs (~2 every 4 d) and ~79 surviving hatchlings; Tasmania banned recreational gillnetting in Macquarie Harbour (1 Nov 2024); `Ross et al. (April 2026)` completed the `4 t/d` MHOP oxygenation pilot, while wet 2025/26 weather drove EPA mid-2026 directives to offset `10.3 t O₂/day`; and DCCEEW (13 Feb 2026) and IUCN (2025) retained **Endangered** status.
- **Grant et al. (2023) vs. Brook (2024) forensic audit:** Reconstructed the full 15-stage female-only RAMAS Metapopulation PVA (`LEX 75748`) and verified Brook (2024)'s diagnosis while uncovering an additional `f_a = S_a m_a` post-breeding Leslie indexing shift (`R0` suppressed from `1.865` to `1.274`, `λ` suppressed from `1.085` to `1.028`), frozen `a_max = 11` in Chen & Yuan `M_CY`, finite/instantaneous rate mixing, multi-segment RAMAS variance resets, and `18/yr` standing-follicle fecundity underestimation.
- **`OpenPVA v2.4.0` schema verification:** `data/parameter-evidence.csv` and `data/vital-rates.csv` compile cleanly in `pva_model()` (`λ_max = 1.1351`, `R0 = 2.3227`, `T_c = 6.40 yr`), pass `validate_age_sex_table()`, and reconcile 100% of cohorts in a 5-replicate smoke test.

## Next action

Barry reviews the Phase 1 Evidence Dossier (`docs/evidence/conceptual-model.md` §7 lists 10 explicit biological & structural decisions) and approves proceeding to **Phase 2** independent adversarial reviews by **Astra (OpenAI Codex)** and **Fable (Anthropic Claude)**.
