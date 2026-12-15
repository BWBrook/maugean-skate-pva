# What do the field collections tell us about egg habitat?

*15 December 2026 · source correction and exploratory re-reading of two published histograms after the [exposure experiment](sensitivity/README.md)*

**Only three of the seven eggs classified as live in the 2017–19 study came from field surveys.** Two came from water shallower than 4 m and one from around 20 m. The two shallow eggs had intact yolks but no subsequent evidence of an embryo. The deeper one had a visible embryo. These few observations support retaining a shallow habitat possibility. They cannot estimate the fraction of eggs laid at any depth.

## Separate the samples

[Moreno et al. (2020), methods and pp. 16–22](https://www.frdc.com.au/sites/default/files/products/2016-068-DLD.pdf#page=32) distinguish the condition of a recovered case, the initial classification of live eggs and development under observation. The [earlier literature table](../literature-2023-2026.md) followed a secondary account in treating the full collection as wild. The counts below follow the primary study.

| Evidence | Count | Interpretation |
|---|---:|---|
| All eggs and cases reported | 110 | 102 empty, seven initially classified as live, one dead near-term embryo |
| Beam trawls | 99 | 96 empty, two initially live and the dead embryo |
| Dive collection | 5 | Four empty and one initially live |
| Laid in captivity | 4 | Two pairs from wild-caught females, included among the seven |
| Empty cases assessed for hatching | 51 | A selected subset assessed from condition, with 41% classified as successful in the text |

Three qualifications affect reproduction of these counts.

- The reported modes account for 108 of 110, including 100 of 102 empty cases. The report leaves two cases unallocated by this arithmetic. We have not assigned a method or location to them.
- [Table 1](https://www.frdc.com.au/sites/default/files/products/2016-068-DLD.pdf#page=38) gives November 2018 for the second field egg while the text on p. 20 gives December. Both are in the warm half-year. The 31-week duration comes from one captive-laid egg that hatched intact. A second developing embryo was removed from the case at 24 weeks. The method included intact yolk as sufficient to classify an egg as live at collection.
- [Page 18 and Fig. 6](https://www.frdc.com.au/sites/default/files/products/2016-068-DLD.pdf#page=34) distinguish predation, damage and signs of hatching. The text specifies 51 empty cases. The flow diagram also contains yolk, developing and unknown categories. It does not give numerical counts at each node. Heavily eroded cases were excluded from the assessment. The 41% is retained as a reported classification statistic. We cannot reconstruct a prospective cohort from this diagram or treat 41% as the probability of surviving a complete incubation in a measured oxygen regime.

## Effort and recovery by depth

The [source check](../../../scripts/digitise_moreno_eggs.py) reads the two raster charts in [Fig. 5](https://www.frdc.com.au/sites/default/files/products/2016-068-DLD.pdf#page=34) from the [checksum-pinned source](../../../data/source-manifest.csv). Panel A shows trawl effort and whether each tow recovered any cases. Panel B counts the cases themselves. Tow duration and area varied. Sampling concentrated on two areas of known skate abundance. Survey methods, effort and spatial coverage all limit the inference.

| Depth group by bin centre | Plotted tows | Tows with cases | Fraction positive |
|---|---:|---:|---:|
| Up to 5 m | 26 | 2 | 7.7% |
| Over 5 through 15 m | 162 | 27 | 16.7% |
| Over 15 m | 84 | 21 | 25.0% |

- [Panel A](egg-depth-tows.csv) shows 50 positive tows among 272. Page 16 reports 50 among 275. If three additional tows were all negative, every allocation of those three among the depth groups preserves the order of the fractions above. There is no evidence about the depths of any missing tows. We use the plotted two-metre bin centres because individual depths at boundaries are unavailable.
- [Panel B](egg-depth-cases.csv) gives 97 cases compared with 99 in the text. The peak is 40 in the bin centred at 7.5 m. The bins here are 2.5 m wide, so the plotted counts cannot be divided by Panel A bar for bar. Thirty cases are in bins wholly below 15 m, with seven in the bin crossing 15 m. **If** the plot omits two cases, allocating both those cases and the crossing bin freely gives 30–39 deep recoveries out of 99. This bounds the assignment of recovered cases under that condition only.
- The [calculations](../../../scripts/check_v1_egg_evidence.R) keep the two shortfalls separate. In each panel the integer digitisation is invariant across 12 combinations of colour threshold and sampling width. That checks sensitivity to image reading. It cannot explain differences between the figures and the text.

The largest bar in the egg histogram is in shallower water. The largest fraction of positive tows is in the deeper group. There is considerable variation within it. The bins centred at 18–22 m account for 17 positive tows out of 50, compared with four of 34 in the remaining deep bins. The three extra negative tows are a bookkeeping sensitivity only. Tow-to-tow variability, clustering, search effort and uneven coverage could change the apparent order. Multiple cases can come from one tow and 96 of the 99 trawl finds were empty. The place of recovery, retention of empty cases, transport and the area swept would all matter in estimating where live eggs were laid. The comparison cannot supply a deposition weight.

## Consequence for the model and data collection

The [archived inputs](../../../data/parameter-evidence.csv) describe the fraction below 15 m as expert judgement. The [V1 projection](../../../R/historical_v1.R) assigns every other capsule the 5–15 m exposure. It also blends only those two layers for juvenile survival. The monitoring data have a distinct 0–5 m series. From January 2014 to December 2023 its median monthly saturation varied from 95.2% to 96.1% across the three zones. In the 5–15 m series the corresponding range was 68.95% to 69.73%. In 34 of 360 surface observations saturation exceeded 100%. The 100% cap in the [perturbation design](exposure-design.md) specifies the experiment's common range for its two layers. It is not a bound on the measurements.

A shallow-water case needs bottom conditions at the occupied depth. Surface values from deep stations cannot establish these. Shallow salinity and temperature variation may matter alongside oxygen. The same report records a small juvenile at about 4 m. [Bell et al. (2016), p. 56](https://www.frdc.com.au/sites/default/files/products/2013-008-DLD.pdf#page=70) describe weak net sampling of the smallest animals and distinguish the broader depth pattern from unresolved juvenile habitat. Neither source supplies juvenile time budgets by depth.

A useful next extract would separate search effort from finds, including unsuccessful searches, tow area or dive duration, method, season, coarse zone and depth band. Record substrate and near-bottom conditions where measured. Distinguish empty cases, intact yolks, visible embryos and evidence of hatching. Preserve the three depth groups, include sampling away from known concentrations and keep the juvenile data separate. Exact locations should remain with the custodians.

The archived baseline hatch probability, exposure curves and predictions have not changed. In particular the short source note on `egg_hatch_surv_benign` in the frozen parameter table must be read with this qualification. Neither recovered cases nor conditional hatching after transfer to captivity give a complete-incubation survival estimate under benign conditions.
