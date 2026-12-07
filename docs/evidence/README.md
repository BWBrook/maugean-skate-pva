# Evidence Dossier (`docs/evidence/`)

Phase 1 populates this directory by combining Barry's local reference materials (`archive/`, gitignored) with live 2023–2026 public literature and agency reports.

## Target Phase 1 artefacts

1. **`archive-catalogue.csv`** — Complete inventory of files in local `archive/` (filename, document type, author/agency, year, topic tags, extracted quantitative highlights, and whether superseded by 2023–2026 sources). Do not dump verbatim third-party copyrighted text.
2. **`literature-2023-2026.md`** — Structured, verified synthesis of 2023–2026 public literature, IMAS/UTAS technical reports, NRE Tas / DCCEEW updates, oxygenation trials, captive breeding/hatching updates, gillnet closures, and abundance/eDNA/telemetry trends, with full citations, DOIs, or stable URLs.
3. **`conceptual-model.md`** — Biological lifecycle order, temporal resolution (`dt`), abstract spatial zoning (Macquarie Harbour zones + Bathurst Harbour coastal route), environmental/hypoxia driver formulation, anthropogenic mortality & conservation levers, hindcast benchmarks, and explicit unresolved uncertainties.
4. **Companion machine-readable tables under `data/`:**
   - `data/parameter-evidence.csv` — formatted directly for `OpenPVA::pva_model(params = read.csv(...))` (`parameter, value, type, unit, source, notes` plus companion uncertainty bounds where needed);
   - `data/vital-rates.csv` — age/stage/sex vital-rate schedule compatible with `OpenPVA::pva_model(rates = ...)`.
