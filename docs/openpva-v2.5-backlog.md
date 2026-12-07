# OpenPVA `v2.5.0` Friction & Feature Backlog (Driven by Maugean Skate PVA)

This ledger is the explicit handoff contract between the **Maugean Skate Repo Agent** (`BWBrook/maugean-skate-pva`) and the **OpenPVA Director** (`BWBrook/OpenPVA`).

## Logging rules

Log an item here **only when real skate modelling proves it**—never speculate upfront. Separate:
- **Generalisable `OpenPVA` core/authoring candidate (`v2.5.0`):** A capability or ergonomic improvement that serves many conservation PVAs (elasmobranchs, estuarine/marine species, multi-zone metapopulations, environmental time series, stage/size dynamics, monitoring/MSE) while respecting `OpenPVA`'s pure-base-R, zero-external-Imports, zero-hidden-state architecture.
- **Skate-specific local process (keep here in `R/`):** Species- or harbour-specific mechanics that belong naturally in a project-defined `pva_process()` / `step_process()` and should **not** bloat `OpenPVA`.

## Summary table

| ID | Short title | Category | Priority | `v2.4.0` workaround status | OpenPVA Director status |
|---|---|---|---|---|---|
| *(none logged yet — Phase 1 in progress)* | — | — | — | — | — |

---

## Entry template (copy for each verified item)

```markdown
### V25-01 — <Concise descriptive title>

- **Category:** `engine` | `authoring` | `spatial` | `environment` | `management` | `diagnostics` | `performance`
- **Priority:** `high` | `medium` | `low`
- **Skate biological need:** What ecological or policy-scenario requirement triggered this?
- **Current `OpenPVA v2.4.0` workaround:** Exact local file/process or boilerplate currently used in `R/` or `scripts/`.
- **Why this generalises beyond Maugean skate:** What broader class of conservation PVAs benefits?
- **Minimal reproducible example (`reprex`):** Short self-contained snippet (< 25 lines) showing the friction or desired behaviour.
- **Director triage note:** *(filled by OpenPVA Director / Barry during `v2.5.0` scoping)*
```
