# Public data and model inputs

The tracked CSVs are sufficient to run the model and its checks. The [historical data notes](../docs/evidence/v1-historical-data.md) describe the source decisions and limitations. The [forecast protocol](../docs/evidence/v1-conditional-protocol.md) specifies which observations enter each likelihood.

## Demographic schedules

[parameter-evidence.csv](parameter-evidence.csv) holds 81 entries. The original 43 reference values and 16 structural choices are joined by 22 V1 parameters. Bounds describe sensitivity ranges. They become probability distributions only where the protocol specifies weights. The historical observation model uses annual dispersion `v1_count_size`, separate from per-deployment `cpue_nb_dispersion_k`. The genetic coefficient is the haploid slope required by `OpenPVA::inbreeding_multiplier()`.

[vital-rates.csv](vital-rates.csv) contains both sexes at ages 0–13. Terminal survival and uncapped survival have separate columns. The static reproductive benchmarks use 24 eggs, hatch probability 0.55 and breeding probability 0.85. [Schedule builders](../R/parameters.R) resolve current parameters before constructing maturity, survival and reproduction. Matching productivity across archetypes requires an explicit choice.

The [egg evidence correction](../docs/evidence/v1-oxygen/eggs.md) qualifies the short note for `egg_hatch_surv_benign`. Moreno et al. (2020) reported 41% from 51 assessed cases. Only three of seven eggs initially classified as live came from wild collection. The remaining four were laid in captivity. The study gives no direct estimate of survival over a full incubation at a specified oxygen exposure. The parameter table used for the forecasts remains byte-identical to the original.

## Survey and tag data

| File | Source and interpretation |
|---|---|
| [historical-survey-effort.csv](historical-survey-effort.csv) | The six sampling designs from Woolley, Moreno & Semmens (2026), Table 1, Fig. 9 and Appendix 1. Strings of representative months are assumptions. The predictor file omits catch outcomes. |
| [historical-observations.csv](historical-observations.csv) | Filtered catches from Table 1, the raw pool and two named site counts from Fig. 8, and the number below 600 mm among fish with lengths in Fig. 2. Published CPUE and ages provide dependent checks. |
| [historical-appendix1.csv](historical-appendix1.csv) | All deployments, years and length groups transcribed from the appendix. The six comparable rows give an alternate size series. Several totals differ from Fig. 2. |
| [historical-length-bins.csv](historical-length-bins.csv) | Digitised 10 mm bin centres by sex in Fig. 2. An empty centre means the bar location is unresolved. Include these counts in bounds. |
| [historical-seasonal-cpue.csv](historical-seasonal-cpue.csv) | Nineteen digitised seasonal estimates and error bars from Fig. 9, in fish per net-hour. They reuse the annual catches. |
| [telemetry-2019-individuals.csv](telemetry-2019-individuals.csv) | Release, last-live dates and outcomes of 25 skates from Moreno et al. (2020), Table 2. Time at risk is reconstructed from dates. |
| [historical-auxiliary-targets.csv](historical-auxiliary-targets.csv) | The Chao abundance scale, summaries and diagnostics, allocation assumptions and three empty close-kin mark-recapture (CKMR) targets. Site shares only enter a sensitivity. The [lock](../docs/evidence/ckmr-preregistration-lock.md) governs CKMR. |

## Environmental data

| File | Resolution and use |
|---|---|
| [epa-bemp-site-mapping.csv](epa-bemp-site-mapping.csv) | Crosswalk between public water-quality stations and zones. Unlocated older stations contribute only to harbour summaries. |
| [historical-do-monthly.csv](historical-do-monthly.csv) and [historical-temp-monthly.csv](historical-temp-monthly.csv) | Monthly station aggregates for the harbour and its zones. Oxygen concentration in mg/L and saturation in percent are distinct. |
| [historical-forcing-monthly-2011-2025.csv](historical-forcing-monthly-2011-2025.csv) | Oct 2011–Dec 2025. Of 2,052 rows, 1,539 cover the three model zones and three depth strata, and 513 are harbour summaries. The fused series prioritises direct saturation measurements. |
| [historical-forcing-2005-2025.csv](historical-forcing-2005-2025.csv) | Forty-two warm and cool seasons. The hindcast uses this coarser source through Sep 2011. A warm year starts the previous November. Oxygenation rates interpolate operational milestones. |
| [historical-logger-monthly.csv](historical-logger-monthly.csv) and [logger-vs-profile-diagnostics.csv](logger-vs-profile-diagnostics.csv) | 378 site, depth and month records, 93 same-day comparisons and 345 zone-month comparisons. These diagnose exposure uncertainty. |

## Rebuild from public sources

The [source manifest](source-manifest.csv) gives the official URL and SHA-256 digest for each of nine inputs. The following commands need `uv` and Poppler. They retain documents and workbooks under the ignored `data-raw/epa/` directory. A changed file fails verification. Investigate a source revision before changing a digest.

```sh
uv run scripts/check_public_sources.py --fetch
uv run scripts/ingest_epa_bemp_data.py
uv run scripts/digitise_woolley.py
Rscript --vanilla scripts/check_v1.R
```

The two extraction scripts regenerate the environmental tables and digitised monitoring summaries. The reported six-year totals in `historical-observations.csv`, effort, Appendix 1 and telemetry are checked transcriptions. The scripts do not reconstruct them by optical character recognition. Keep originals, intermediate images and bulk simulation results out of Git.
