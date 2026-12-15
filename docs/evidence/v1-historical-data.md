# What the historical observations measure

*Phase 3C.1b · 15 December 2026*

The hindcast links monthly exposure to six survey years. It uses filtered catches, the size composition of measured fish and a separate record of tagged skates. Several other summaries describe these same animals. Treating them as independent samples would exaggerate the information in the record. The [analysis protocol](v1-conditional-protocol.md) sets out the likelihood and forecast checks. The [data dictionary](../../data/README.md) and [source manifest](../../data/source-manifest.csv) give the files, retrieval instructions and checksums.

## Exposure from November 2004 to December 2025

[Public EPA Tasmania monitoring releases](https://epa.tas.gov.au/about-the-epa/release-of-environmental-monitoring-information) supply the water profiles and logger records. The [ingestion script](../../scripts/ingest_epa_bemp_data.py) standardises station names, screens readings, removes duplicate measurements and reduces depth profiles before aggregating stations. Concentration is in mg/L. Saturation is expressed as a percentage, with differences given in percentage points (pp).

| Source | Retained records | Use |
|---|---:|---|
| August 2024 BEMP sonde worksheet | 145,349 | Direct saturation at 14 stations from October 2011 to July 2024 |
| December 2025 BEMP oxygen workbook | 151,057 | Concentration profiles for 169 of 171 months. August and September 2021 are absent from this workbook |
| April 2026 EPA oxygen workbook | 54,581 | Direct saturation and concentration, including sparse earlier profiles |
| Combined temperature workbook | 199,058 | Temperature profiles for matching and conversion |
| Logger archive | 378 site-depth-months | Independent exposure diagnostics from six instrument workbooks. The locations workbook is metadata |

The 154 months of direct sonde readings cover all 1,386 zone × month × stratum combinations, including the two missing months and previously incomplete cells in May 2023. From August 2024 to December 2025, the WHA has 51 direct EPA readings at this resolution. The 102 Table Head and Swan Basin cells use Benson–Krause conversion. The model only uses the three zone series. The [monthly table](../../data/historical-forcing-monthly-2011-2025.csv) also contains a harbour aggregate.

The conversion uses median salinity in overlapping profiles, by zone and depth. In the order 0–5 m, 5–15 m, >15 m, the results are as follows.

| Zone | Effective salinity (PSU) | In-sample saturation RMSE (pp) |
|---|---|---|
| Table Head | 11.31 / 26.16 / 30.55 | 3.60 / 3.13 / 0.70 |
| Swan Basin | 14.45 / 26.52 / 30.83 | 4.92 / 3.01 / 0.59 |
| WHA | 7.94 / 23.62 / 30.30 | 3.54 / 5.68 / 0.63 |

A common 16.25 PSU previously underestimated mid-depth saturation in Table Head and Swan Basin by about 3.7 pp. The field `do_pct_conversion_se` stores the conversion RMSE in converted cells. Its name is historical. This is a residual scale, with zero assigned to direct measurements for the conversion error alone. The sensitivity analysis shifts all converted cells in the same direction by one such unit. Temporal correlation, station placement and unsampled extremes remain uncertain. Temperature has some climatological fills and serves as metadata after conversion. There is no separate fitted temperature hazard.

Before October 2011 the [seasonal series](../../data/historical-forcing-2005-2025.csv) supplies the same oxygen profile to all three zones. In the full 42-season table, 29 seasons combine sonde and BEMP data, 11 have sparse EPA data and two are proxies (cool 2005, warm 2010). The warm season starts the previous November. An alternative spin-up uses calendar-month means by zone and depth over October 2011–December 2013. This tests sensitivity to the sudden introduction of spatial contrasts.

### What a monthly profile misses

The [logger audit](../../data/logger-vs-profile-diagnostics.csv) distinguishes 93 comparisons on actual cast days at 9–11 m from 345 zone-month comparisons across depth classes. WHA and WHA2 are separate instrument series. The near-farm 10 m series uses its regular native clock after rounding Excel times to the nearest second. Gordon River bottom observations are shallow. King River bottom observations without a nominal depth do not enter a depth match. The retained monthly records span parts of 2013–2024.

| WHA 10 m record | Logger median | Profile median | Difference in mg/L |
|---|---:|---:|---:|
| 27 April 2019 | 2.065 | 6.740 | −4.675 |
| April 2019 | 2.180 | 6.955 | −4.775 |
| 21 May 2019 | 1.925 | 5.160 | −3.235 |
| May 2019 | 1.870 | 6.743 | −4.872 |

On 27 April, 72 readings gave a 10th–90th percentile range of 1.830–2.489 mg/L. Two nearby casts and a fixed logger can sample different water. These contrasts cannot determine the exposure of tagged animals, prove an instrument fault or identify the cause of mortality. The event model therefore estimates excess loss separately from the monthly oxygen response.

### Oxygenation and netting

[Ross et al. (2026), pp. 21 and 49](https://www.frdc.com.au/sites/default/files/products/2023-087-DLD.pdf) describe the stages of oxygen injection. Daily means interpolated from the milestones are assumptions. Weighting the monthly proxies by days gives 0.1474 and 0.9822 t/day in warm and cool 2024, then 1.7779 and 2.4296 in 2025. They supersede the inconsistent seasonal annotations at [the original 3C.1 snapshot](https://github.com/BWBrook/maugean-skate-pva/tree/b7c649e). The observed oxygen series already includes any effect of the trial. The hindcast adds no further oxygen for injection.

The monthly gillnet mortality schedule is a scenario assumption of 0.020 per year before November 2023, 0.010 for the following year and 0.002 from November 2024. Two alternatives remove this increment or restrict it to skates at least 550 mm long. These choices address possible overlap with ordinary mortality and uncertainty about juvenile vulnerability.

## Six monitoring years

[Woolley, Moreno & Semmens (2026)](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf) provide separate denominators. Table 1 filters deployments for the catch-rate analysis. Figure 2 describes size, Figure 8 describes location and Appendix 1 includes the broader catch pool. The [figure extraction](../../scripts/digitise_woolley.py) uses the archived file digest, integer bar heights and published totals. WHA means the World Heritage Area, TH means Table Head.

| Year | Table 1 catches / deployments | Mean soak (h) | Fig. 2 <600 mm / measured | App. 1 <600 mm / classified | Fig. 8 WHA / TH / other |
|---|---:|---:|---:|---:|---:|
| 2014 | 158 / 328 | 2.7 | 30 / 161 | 26 / 156 | 14 / 111 / 38 |
| 2021 | 45 / 380 | 1.9 | 1 / 44 | 1 / 44 | 8 / 32 / 5 |
| 2022 | 24 / 420 | 1.6 | 6 / 24 | 6 / 23 | 13 / 6 / 6 |
| 2023 | 57 / 300 | 1.8 | 10 / 50 | 10 / 50 | 22 / 30 / 5 |
| 2024 | 101 / 315 | 1.5 | 11 / 99 | 8 / 100 | 47 / 52 / 3 |
| 2025 | 105 / 424 | 1.6 | 8 / 104 | 8 / 104 | 46 / 47 / 12 |

- The [subsequent effort check](v1-effort/README.md) documents a conflict between the stated two-hour restriction and the 2014 mean. The annual Table 1 means remain the inputs to the frozen forecast. The individual distributions, filter sequence and precise definition of the average require confirmation.
- Figure 2 percentages and sex totals define the primary small-fish sample. The 600 mm cutoff is an observed length class. Age and maturity remain latent. The appendix totals in the two size columns differ from its length-frequency totals in 2014, 2022 and 2024. Use those two columns together in the alternative analysis.
- The [length histogram](../../data/historical-length-bins.csv) preserves the 9 male fish in 2014 and 18 in 2025 whose exact bins the digitisation could not recover. Bounds allow any placement of those fish and any position within each recorded bin. Neither binned lengths nor their back-calculated ages supply a second likelihood.
- In Figure 8, 47 of 102 gives 46% in the WHA in 2024. Extra areas were sampled, so the remainder after TH and WHA cannot be assigned to Swan Basin. The focal comparison conditions on TH plus WHA. It remains sensitive to effort by site, which is unavailable.
- The [19 seasonal estimates](../../data/historical-seasonal-cpue.csv) are digitised from Figure 9. Their uncertainty and dependence preclude using a seasonal ratio as an additional likelihood. No published peak-season label enters a predictor. Table 1 counts divided by rounded net-hours need not reproduce the report's mean of seasonal estimates.

## Tagged animals and the abundance anchor

[Moreno et al. (2020), Table 2 and p. 28 footnote 2](https://www.frdc.com.au/sites/default/files/products/2016-068-DLD.pdf) record 25 tagged skates, 11 deaths, seven exits and seven survivors. The printed death date denotes the last day alive. Risk starts the day after tagging. Death occurs the day after the last-live date. This gives 4,620 surviving animal-days and 11 event days, with eight deaths in January–April and three in May–July 2019. The calendar takes precedence over isolated one-day discrepancies in follow-up or detection columns. A Kaplan–Meier summary using the reported follow-up durations gives 0.434 (Greenwood SE 0.116). The event-time likelihood uses the dates once.

The [window and exit diagnostics](v1-audit/telemetry.csv) use 0.695 annual background survival for large tagged animals. Under independent right censoring, fitted cumulative excess loss is 0.287 over January–April, 0.441 over January–July or 0.396 under a constant excess hazard over the monitoring year. These refer to different durations. Windows were chosen with knowledge of the timing of deaths. Exit fates and tag representativeness are uncertain.

[Bell et al. (2016), pp. 19, 48–49 and 60](https://www.frdc.com.au/sites/default/files/products/2013-008-DLD.pdf) report the closed-population Chao estimate of 3,177 (1,827–6,247) using 275 tags and nine recaptures. The estimate spans sampling in 2012–14. The authors flagged underrepresentation of fish below 500 mm and excluded small skates from their interpretation. There was no measured hard cutoff at 550 mm. The analysis treats it as a 2014 scale proxy, pairing a vulnerability threshold of 550 mm with the historical all-free-swimmer interpretation. A count-rate intercept can absorb either scale. The surveys cannot identify which is correct.
