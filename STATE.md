# Project State — Maugean Skate (*Zearaja maugeana*) PVA

Updated: 14 December 2026, Australia/Hobart. **Phase 3B.1 complete (`22 / 22` checks PASS): empirical public EPA/BEMP DO (`205,638` QC obs) & temperature (`199,058` QC obs) ingested into `data/`, historical MHOP timeline & Woolley denominators corrected, end-to-end DO–demography coupling & evolving `O4` $\text{O}_2$ mass balance verified across all three models, all 6 residual defects closed, analytical `O3–O4` bounds quantified, and `V1` / CKMR inference protocol frozen.**

- **Repository:** `BWBrook/maugean-skate-pva` (public, MIT code / CC BY-SA 4.0 content, public data only)
- **Target PVA engine:** [`BWBrook/OpenPVA`](https://github.com/BWBrook/OpenPVA) **`v2.4.0`** (release commit `4ae7f5826da440ee93c8c9100be5cf17fef25bf2`, Zenodo DOI `10.5281/zenodo.24822173`)
- **Local archives:** `archive/` (`19` files, read-only/gitignored) & `data-raw/epa/` (downloaded public EPA/BEMP `.xlsx`/`.zip` & FRDC PDF, gitignored)
- **`OpenPVA v2.5.0` backlog (`docs/openpva-v2.5-backlog.md`):** Updated `V25-01` reprex (`mature = FALSE` verified native execution in `T22`); engine handoff deferred until after `V1` hindcasts.

## Phase tracker

| Phase | Scope | Status | Key outputs |
|---|---|---|---|
| **Phase 0** | Public repo creation & scaffold (`AGENTS.md`, `docs/plan.md`, gitignored `archive/`) | **Complete (7 Dec 2026)** | Repo scaffold live on `origin/main` |
| **Phase 1** | Catalogue & extract `archive/` + 2023–2026 live literature refresh + Grant et al. (2023) audit | **Complete (7 Dec 2026)** | [`docs/evidence/archive-catalogue.csv`](docs/evidence/archive-catalogue.csv), [`docs/evidence/literature-2023-2026.md`](docs/evidence/literature-2023-2026.md), [`data/parameter-evidence.csv`](data/parameter-evidence.csv), [`data/vital-rates.csv`](data/vital-rates.csv) |
| **Phase 2** | Blind cross-lab review (`gpt-6.3-astra` + `claude-fable-5-2`) → reconciled simulation blueprint | **Complete (14 Dec 2026)** | [`docs/evidence/phase2-cross-lab-review.md`](docs/evidence/phase2-cross-lab-review.md), [`docs/evidence/conceptual-model.md`](docs/evidence/conceptual-model.md) |
| **Phase 3A** | `V0` verification (`T01–T12`) + annual/seasonal prototypes in `OpenPVA v2.4.0` (`4ae7f58`) | **Complete (14 Dec 2026)** | Initial `V0` codebase & lifecycle diagrams |
| **Phase 3B** | `V0.1` fixes (`T13–T15`), native egg stage (`T16`), CRN tapes, `O1–O4` (`T17`), `V1` scaffold (`T18`) | **Complete (14 Dec 2026)** | [`R/`](R/), [`docs/evidence/v0-verification-report.md`](docs/evidence/v0-verification-report.md), [`docs/openpva-v2.5-backlog.md`](docs/openpva-v2.5-backlog.md) |
| **Phase 3B.1** | Empirical EPA/BEMP DO & temp ingestion (`T21`), Ross 2026 MHOP + Woolley denominators + fold guards, time-scaled end-to-end DO–demography coupling & `O4` mass balance (`T19`), all 6 defect regressions (`T20`), `O3–O4` equilibrium bound & `V25-01` fix (`T22`), frozen `V1`/CKMR protocol | **Complete (14 Dec 2026)** | [`scripts/ingest_epa_bemp_data.py`](scripts/ingest_epa_bemp_data.py), [`data/historical-do-monthly.csv`](data/historical-do-monthly.csv), [`data/historical-temp-monthly.csv`](data/historical-temp-monthly.csv), [`data/epa-bemp-site-mapping.csv`](data/epa-bemp-site-mapping.csv), updated [`data/historical-*.csv`](data/README.md), `22/22` `T01–T22` PASS |
| **Phase 3C** | `V1` hindcast model competition (`H0–HX`), CKMR Stage B pre-registered lock, and `V2–V3` core management comparisons | **Next (awaiting Barry's review)** | Posterior `H0–HX` comparison, frozen CKMR predictions & structural policy ensembles |
| **Phase 3D** | `V4–V5` Value of Information (`EVPI`, `EVSI`), pedigree/genetics & final cross-lab audit | **Planned** | VoI analyses, genetics diagnostics & independent cross-lab audit |

## Next action

Barry reviews Phase 3B.1 deliverables—[`docs/evidence/v0-verification-report.md`](docs/evidence/v0-verification-report.md) (`22/22` PASS, coupled `O4` `A0/A2/A4/A6` contrasts, analytical `f_A2` bound), [`docs/evidence/v1-historical-data.md`](docs/evidence/v1-historical-data.md) (empirical EPA/BEMP series + frozen `V1` likelihood/rejection protocol), and [`docs/evidence/ckmr-preregistration-lock.md`](docs/evidence/ckmr-preregistration-lock.md)—then approves **Phase 3C (`V1` hindcast fitting & `V2–V3` ensembles)**.
