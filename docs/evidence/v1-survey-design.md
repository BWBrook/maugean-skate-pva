# Survey information needed to separate availability and population change

*15 December 2026 · Phase 3C.3 readiness assessment*

The priority is to recover the sampling design behind the six monitoring years. [Woolley, Moreno & Semmens (2026), methods, Table 1 and Appendix 1](https://www.utas.edu.au/__data/assets/pdf_file/0005/1943078/2025-Macquarie-Harbour-Maugean-skate-population-status-and-monitoring-report.pdf) describe stratification and coverage of three main areas on each trip. The summaries do not supply the joint distribution of effort, soak, season, site and capture size. A search of the public report and project catalogues did not locate a verified public deployment file. This study has used no unpublished partner records. No data request has been sent.

## Three quantities that could change the interpretation

1. **Soak duration.** The ratio of 2024 to 2014 catch per deployment is 0.666. When catch scales with soak to power $\delta$, the ratio adjusted using mean soaks is $(101/315)/(158/328)\times(2.7/1.5)^\delta$. It crosses one at $\delta=0.6925$. A contrast of two annual means cannot estimate the exponent. We need differences in soak on comparable trips within years. An early retrieval triggered by a catch or poor conditions makes duration informative.
2. **Season and location.** Winter and spring give opposite comparisons with 2014 in both 2024 and 2025. The raw WHA to Table Head catch odds rose by $(46/47)/(14/111)=7.76$ between 2014 and 2025. A factor of 7.76 in relative effective effort alone would give the same change if relative density and catchability stayed fixed. This identity places no probability on such a shift. Report the actual effort allocation, design weights and hydrographic exposure within seasons.
3. **Size and capture.** The sex-specific [within-class contrasts](v1-diagnostics/README.md#lengths-within-the-two-size-classes) require a check of mesh, inclusion, measured length, sex, recapture and habitat. The 2014 absolute scale is a separate issue. [Bell et al. (2016)](https://www.frdc.com.au/sites/default/files/products/2013-008-DLD.pdf) describe limited sampling of small skates. A fitted intercept for the relative survey series cannot determine the number of uncaught small animals.

## Minimum public extract

The [input check](../../scripts/check_v1_deployments.R) accepts two harmonised data frames. These are working names for testing. A source can use other names or units if its transformations are documented. Use coarse area and depth groups suitable for public release. Omit exact locations, personally identifying details and original tag or vessel identifiers.

| Table | Fields and meaning |
|---|---|
| Net deployments | Unique `set_id`, `year`, `month`, anonymous `trip` within year, `zone` (TH, SB, WHA, other, unknown), `gear` category, `depth_band`, `soak_hours`, integer skate `catch` including zeros and recaptures, logical `included` in Table 1, `exclusion` reason where excluded. Include sets with no fish. Retain known metadata gaps on excluded rows. |
| Captures | One row per catch event with unique `capture_id`, `set_id`, `sex` (F, M, U), `tl_mm` as measured or missing, and logical `in_histogram` for Figure 2. A capture ID identifies an event. A separate anonymous repeat-animal key would allow recapture sensitivity. |
| Useful additions | Sampling stratum and selection probability, actual mesh and net length, depth at set, daylight or time band, protocol, reason for retrieval, original size-class flag including the treatment of 600 mm, length missingness, recapture status and distinct inclusion flags for other figures. |

A public aggregate fallback would cross year, trip or month, area, depth band, gear and **narrow soak intervals**. Include set count, zero count, hours and their range, catch count and variance, and the joint length-by-sex counts with unknowns retained. Request the same summary before and after each filter. Separate margins lose dependence among captures from the same set. A single mean soak per year leaves duration and year confounded.

## Checks before using any new file

- Reproduce the [annual margins](v1-historical-data.md), first all 2,235 deployments and 497 catches, then 2,167 and 490 in the filtered sample. At least 1,677 filtered deployments caught no skate. Figure 2 covers 482 fish with 66 below 600 mm. Page 17 reports 477 classified fish with 61 below 600 on the filtered sets. Identify the five extra measurements if samples nest. Reconcile size and sex fields separately and tabulate fish exactly on the boundary.
- Run `v1_check_deployments(sets, fish)` from the [script](../../scripts/check_v1_deployments.R). It checks capture links, set counts, exclusions, survey coverage and rounded mean soak. Inspect `difference` even when `consistent` is true. Close agreement after rounding does not guarantee the same inclusion rule. Compare `filtered` against the page 17 sex counts 235, 250 and 5 unknown, and the size counts 61, 416 and 13 unknown. Explain discrepancies before changing any row.
- Inspect `overlap` and `matched_sets`. Each cell combines zone, season, gear and depth band. Intersect yearly ranges of soak within cell. `time_contrasts` is the sum of squared log-duration departures from that cell's within-year means. A zero leaves no direct duration contrast there. Overlapping ranges alone allow gaps in support. Check trip, exact month, duration distributions and reasons for early retrieval before assuming exchangeability.
- The script reads the public annual targets and runs fabricated fixtures when executed directly. It never imports a deployment file or publishes individual records. Existing raw and local directories remain outside Git.

## Planned comparison if support is adequate

Estimate catch per standard deployment in the same sampled strata and seasons in each year. Define target weights and a reference soak from common design support before inspecting the new cell-level outcomes. Report the retained fraction of deployments and catches. Repeat using pairwise overlap for 2022–23, 2022–24, 2014–24 and 2014–25. If common support collapses, report the separate strata and the scope of any extrapolation.

Work on counts with a fitted duration response and replicate trip effects. Compare proportional time, saturation and no time response within supported ranges. Model zeros with the count distribution first and assess excess zeros out of trip. Condition length, sex and missingness on those same captures. A joint model can then compare fixed and time-varying site use, cohort pulses and size-dependent availability. Evaluate with held trips and later survey blocks against simple seasonal and constant benchmarks, preserving the original retrospective split as historical evidence.

A smaller standardised rebound would quantify the effect of design under the new model. A persistent rebound would still admit availability, movement and demography. Independent survival, recruitment or abundance evidence is needed to attribute it. Any new fit is a separate analysis from [Stage B](ckmr-freeze/README.md).
