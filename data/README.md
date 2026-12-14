# Public Derived Data (`data/`)

Small, public, properly attributed tabular inputs live here (e.g. `parameter-evidence.csv`, `vital-rates.csv`, and future public environmental or catch-effort summary series compiled in Phase 3 `V1`) with full source citations in [`docs/evidence/`](../docs/evidence/README.md).

Never commit raw third-party PDFs, bulk files (`> ~1 MB`), or sensitive live monitoring coordinates here; local reference documents remain in gitignored `archive/` and regenerable outputs in gitignored `outputs/`.

## Schema & Provenance Notes

### `data/parameter-evidence.csv`
- **Schema:** `parameter,value,type,unit,plausible_min,plausible_max,evidence_tier,source,notes` (`59` parameters: `43` provisional Phase 1 reference values + `16` Phase 2 structural/observation/oxygenation/genetics parameters).
- Compatible directly with `OpenPVA::pva_model(params = read.csv("data/parameter-evidence.csv"))` and `OpenPVA::describe_parameters()`.
- **Note on `inbreeding_lethal_equivalents`:** Direct inspection of `OpenPVA::inbreeding_multiplier()` confirms `exp(-lethal_equivalents * inbreeding)`, so the parameter is the **haploid slope $\beta = 2B/2$** (`0.0` purged reference; `1.57`, `3.145`, and `6.00` corresponding to diploid lethal equivalents $2B = 3.14, 6.29, 12.0$).

### `data/vital-rates.csv`
- **Schema:** `age_min,age_max,sex,tl_mm_vbgf,p_surv_benign,p_surv_uncapped,p_mature,p_mature_hazard,p_mature_vbgf,eggs_per_female,hatchlings_benign,hatchlings_operational,hatchlings_if_mature,grant2023_p_surv,grant2023_p_surv_uncapped` (`28` rows: ages `0–13` with terminal `13..Inf` cap for `"F"` and `"M"`).
- **Important Phase 2/3 rule on static vs. dynamic rates:** Static egg/hatchling columns in `vital-rates.csv` (`eggs_per_female`, `hatchlings_benign`, `hatchlings_operational`, `hatchlings_if_mature`) are deterministic reference verification checks computed at `E = 24.0`, `H = 0.55`, and `b = 0.85` (`operational`). **Phase 3 simulation models compute active fecundity, joint early-life draws (`C = pi * b * E * H * J`), and longevity-consistent survival schedules (`10 / 13 / 17 yr`) dynamically from `params`**, so parameter overrides never silently fail to propagate.
- **Note on `OpenPVA v2.4.0` column rules:** `OpenPVA::pva_model()` treats any non-numeric column in `rates` outside `(age, age_min, age_max, sex)` as a stratification (`by`) key rather than metadata, so provenance notes live here rather than inside a CSV `notes` column:
  - **`tl_mm_vbgf`:** Two-parameter von Bertalanffy growth curve (`van Werven et al., 2025`, `DOI: 10.1071/mf24240`): fixed `L0 = 103.50 mm TL`; females `L∞ = 843.53 mm, k = 0.27 yr⁻¹`; males `L∞ = 747.47 mm, k = 0.32 yr⁻¹`.
  - **`p_surv_benign` & `p_surv_uncapped`:** `exp(-M)` using the three-method hazard mean of:
    1. Peterson & Wroblewski (1984): $M_{\text{PW}}(a) = 1.92 \cdot W_{\text{dry},a}^{-0.25}$, where $W_{\text{wet},a} = 70.932 \exp(0.0047 \cdot TL_{\text{mm},a})$ (`Moreno et al.`) and $W_{\text{dry},a} = W_{\text{wet},a} / 5$;
    2. Chen & Yuan (2006) at $a_{\max} = 13\text{ yr}$: $\exp(1.46 - 1.01 \ln 13) = 0.3230\text{ yr}^{-1}$;
    3. Jensen (1996) at $a_{\text{mat}} = 5\text{ yr}$: $1.65 / 5 = 0.3300\text{ yr}^{-1}$.
    `p_surv_benign` sets `0.0` at terminal `13+` (`plus_group = FALSE`); `p_surv_uncapped` preserves `exp(-M)` at age `13` (`0.709474` F / `0.700315` M).
  - **`p_mature`, `p_mature_hazard`, `p_mature_vbgf`:** `p_mature` is the provisional maturity prevalence ogive (`0,0,0,0,0.15,0.75,0.90,1.0...` F per Grant/Awruch; provisional `0,0,0,0.05,0.30,0.85,0.95,1.0...` M); `p_mature_hazard` is the irreversible transition probability among remaining immature individuals $h_a = (p_a - p_{a-1})/(1 - p_{a-1})$; `p_mature_vbgf` evaluates logistic maturity (`slope = 0.04 mm⁻¹`) directly on `tl_mm_vbgf` at `TL50 = 665 mm (F)` / `633 mm (M)` (`A50 = 5.27 yr F / 5.40 yr M`).
  - **`hatchlings_benign` vs. `hatchlings_operational` vs. `hatchlings_if_mature`:** `hatchlings_benign = 24 * 0.55 * p_mature` (`R0 = 2.32270, λ = 1.13512`); `hatchlings_operational = hatchlings_benign * 0.85` (`R0 = 1.97429, λ = 1.10685`, age-5 total `= 8.415`); `hatchlings_if_mature = 13.2` for mature-eligible female ages `4+` (conditional on maturity).
  - **`grant2023_p_surv` & `grant2023_p_surv_uncapped`:** Exact `Grant et al. (2023)` natural survival (frozen `a_max = 11` in Chen & Yuan `M_CY`); `grant2023_p_surv_uncapped` retains age-13 survival (`0.695579` F) needed for exact Grant parity (`R0 = 1.27444, λ = 1.02797`).
