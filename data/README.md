# Public Derived Data (`data/`)

Small, public, properly attributed tabular inputs live here (e.g. `parameter-evidence.csv`, `vital-rates.csv`, public environmental or abundance summary series) with full source citations in [`docs/evidence/`](../docs/evidence/README.md).

Never commit raw third-party PDFs, bulk files (`> ~1 MB`), or sensitive live monitoring coordinates here; local reference documents remain in gitignored `archive/` and regenerable outputs in gitignored `outputs/`.

## Schema & Provenance Notes

### `data/parameter-evidence.csv`
- **Schema:** `parameter,value,type,unit,plausible_min,plausible_max,evidence_tier,source,notes`
- Compatible directly with `OpenPVA::pva_model(params = read.csv("data/parameter-evidence.csv"))` and `OpenPVA::describe_parameters()`.

### `data/vital-rates.csv`
- **Schema:** `age_min,age_max,sex,tl_mm_vbgf,p_surv_benign,p_mature,eggs_per_female,hatchlings_benign,hatchlings_if_mature,grant2023_p_surv` (28 rows: ages `0–13` with terminal `13..Inf` cap for `"F"` and `"M"`).
- **Note on `OpenPVA v2.4.0` column rules:** `OpenPVA::pva_model()` treats any non-numeric column in `rates` outside `(age, age_min, age_max, sex)` as a stratification (`by`) key rather than metadata, so provenance notes for `vital-rates.csv` are documented here rather than inside a per-row CSV `notes` column:
  - **`tl_mm_vbgf`:** Two-parameter von Bertalanffy growth curve (`van Werven et al., 2025`, `DOI: 10.1071/mf24240`): fixed `L0 = 103.50 mm TL`; females `L∞ = 843.53 mm, k = 0.27 yr⁻¹`; males `L∞ = 747.47 mm, k = 0.32 yr⁻¹`.
  - **`p_surv_benign`:** `exp(-M)` using the three-method mean of Peterson & Wroblewski (1984) (`w_wet = 70.932 * exp(0.0047 * TL_mm)`, `w_dry = w_wet / 5`), Chen & Yuan (2006) with `a_max = 13 yr` (`exp(1.46 - 1.01 * ln(13)) = 0.3230 yr⁻¹`), and Jensen (1996) (`1.65 / 5 = 0.3300 yr⁻¹`); `0.0` at terminal `13+` cap (`plus_group = FALSE`). Sensitivity runs test `max_age = 10` and `17`.
  - **`p_mature`:** Female maturity ogive (`0, 0, 0, 0, 0.15, 0.75, 0.90, 1.00...`) from `Awruch et al. (2021)` (`DOI: 10.1002/aqc.3579`); male ogive (`0, 0, 0, 0.05, 0.30, 0.85, 0.95, 1.00...`) reflecting smaller `TL50` (~`633 mm` vs `665 mm` for females).
  - **`eggs_per_female`, `hatchlings_benign`, `hatchlings_if_mature`:** Baseline wild anchor `24.0 eggs/mature female/yr` × `0.55` benign hatching survival (`13.2` hatchlings of both sexes if mature; `hatchlings_benign = hatchlings_if_mature * p_mature` for unconditional `life_table_metrics()` vs `hatchlings_if_mature` for conditional `step_reproduction()`).
  - **`grant2023_p_surv`:** Exact `Grant et al. (2023)` natural survival (frozen `a_max = 11` in Chen & Yuan `M_CY`) retained for Phase 3 parity verification.
