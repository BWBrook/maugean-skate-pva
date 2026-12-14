# `V1` Public Historical Forcing & Observation Dossier (`2005–2025`)

*Assembled 14 December 2026 (Phase 3B) — all series derived strictly from verified public reports and peer-reviewed publications.*

---

## 1. Purpose & Conditional Reconstruction Discipline

Because continuous, site-by-depth raw time series from EPA Tasmania BEMP loggers are not included in public tables, [`data/historical-forcing-2005-2025.csv`](../../data/historical-forcing-2005-2025.csv) explicitly tags every hydrological/DO regime row as `reconstructed_proxy`, distinct from `empirical_reported` and `policy_milestone_dated` entries. Consequently, `V1` hindcasts are treated strictly as **conditional historical reconstructions** spanning `2005–2025` (spin-up before the `2009/10` DO step-down to test selectivity-truncation vs. true birth-rate hypotheses for `2006–2008` vs. `2009+` back-calculated cohorts).

## 2. Public Observation & Auxiliary Constraint Tables

1. **[`data/historical-observations.csv`](../../data/historical-observations.csv):** Standardised IMAS gillnet series (`114 mm` stretched mesh, `50 m`, soak `<2 h`) from [Woolley, Moreno & Semmens (June 2026)](literature-2023-2026.md):
   - CPUE dropped `-64%` (`2021`, `0.06 ± 0.03`) and `-77%` (`2022`, `0.04 ± 0.02`) relative to `2014` (`0.17 ± 0.03 N/net/hr`), before rebounding in `2023` (`0.11 ± 0.05`), `2024` (`0.21 ± 0.07`, **Aug–Oct restricted sampling & WHA surge**), and `2025` (`0.15 ± 0.06`).
   - `<600 mm` juvenile catch share shifted strongly (`18.6%` in `2014` → `2.3%` in `2021` → `25.0%` in `2022` → `20.0%` in `2023` → `11.0%` in `2024` → `7.7%` in `2025`), explicitly flagged with `sampling_bias_flag` so `HQ` (seasonal availability/catchability) competes fairly against `HE/HJ/HA/HM/HX`.
2. **[`data/historical-auxiliary-targets.csv`](../../data/historical-auxiliary-targets.csv):** Separates CPUE from non-CPUE evidence:
   - `2014` closed Chao `Mth` $N = 3,177$ (`1,827–6,247`; Bell et al. 2016) with both `0+` free-swimming and gear-vulnerable estimand interpretations;
   - `2019` acoustic telemetry (`11/25 = 0.44` observed deaths over `348 d`; sensitivity bounds `14/25 = 0.56` censored and `11/18 = 0.6111` in-array);
   - `2021–2025` dart/genetic tagging (`10/10` recaptures at release zone out of `317` tagged skates, constraining high-exchange `HM` mixing);
   - Primary catch sex ratio (`389 F : 402 M = 49.18% F`) and Bathurst Harbour functional absence (`N = 0`).

## 3. Dated Policy & Pilot Forcing Milestones (`2005–2025`)

- **`2009–2010`:** Mid-deep harbour DO shifts downward from pre-2009 reference (`~55%` sat, EPA Site 12) to `~26–29%` sat degraded regime.
- **`2014–2015` → `2018–2023`:** Salmon biomass peaks `>20,000 t` (`2014/15`) before staged caps (`9,500 t`, TPDNO `500.1 t N/yr`).
- **`2019` (`Nov 2018–Apr 2019` warm window):** Known acute hypoxia/thermal event corresponding to `11/25` tracked mortality.
- **`1 Nov 2023` & `1 Nov 2024`:** Mandatory 2-h soak / spatial rules (`2023/24`), then complete Macquarie Harbour **recreational gillnet ban** (`2024/25`, reducing incidental mortality from provisional `0.02 yr⁻¹` to `0.002 yr⁻¹`).
- **`Oct 2024–Jan 2025`:** Barge *Wombat* MHOP trial injects `~242 t O₂` at up to `~4 t/d` (`1.34 t/d` warm-season average across 180 d), followed by the wet `2025/26` spring–summer impeding natural deep recharge.
