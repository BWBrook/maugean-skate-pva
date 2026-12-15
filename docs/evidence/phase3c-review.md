# Independent V1 reviews

## Methods review

*15 December 2026 · before fitting the annual monitoring catches*

Barry Brook assigned OpenAI Codex the implementation lead after the Gemini 4 Neon Phase 3C.1 prototype. The [Phase 2 review](phase2-cross-lab-review.md) records the earlier cross-lab work. For this pass Anthropic Claude Fable 5.2 (`claude-fable-5-2`) reviewed a supplied text packet independently. The packet contained public methods, source tables, code excerpts and initial synthetic diagnostics. The reviewer had no tools, private reports, CKMR results or fitted monitoring results. It did not execute the programs or see the subsequent full calibration runs. This summary records the project team's interpretation and response. The experiments are the implementation team's work.

## Decision

Proceed with a conditional, retrospective forecast check and a descriptive full-period reconstruction once the specified tests are met. The review did not endorse a causal ranking of mechanisms, management weights or an unconditional forecast. The forecast split is known to the analysts. Only the separate close-kin comparison is held outside development.

## Issues and dispositions

| Issue raised | Implementation and evidence |
|---|---|
| The tagged animals could determine support for an adult event. | [Paired experiments](v1-audit/tag-confusion.csv) remove the event likelihood from the same surveys. With an acute event, full-period recovery of HA rose from 41.5% to 86% on adding tags. The protocol reports survey-only and joint evidence. January–April, January–July and a constant excess hazard share prior mass. |
| A wrong retention curve can look like an oxygen effect on eggs. | [Independent off-grid test](v1-audit/early-attribution.csv) with 594 mm midpoint and slope 0.0425. HE or HJ led in 20% of full cases, identical to plain H0, and in 21.5% of training cases against 24.5%. Retain both selectivity dimensions and both productivity settings. Also test length scatter. |
| The sign of an apparent recovery depends on assumed fishing time. | Integrate the exposure exponent at 0, 0.5 and 1. Compare conditional results at each level. |
| Spring catchability receives little training information. | Integrate early, central and late proxy calendars. Publish posterior and prior masses for the spring response and compare seasonal predictions with Figure 9 descriptively. |
| Movement confounds effort and cannot change aggregate catch under the neutral design. | Verify H0/HM equality row by row. Reserve the focal site likelihood for a sensitivity. Vary WHA effort over time in both directions. Replace the spatially uniform spin-up with an early zone climatology as a check. |
| Dispersion assumptions can dominate rejection. | Integrate three annual count dispersions and three length precisions. Run distinct reference, diffuse and tight refitted tests. [Synthetic power](v1-audit/power.csv) includes a dispersed generator. |
| A 2006–08 pulse can put animals at the age cap in the tag window. | Remove the pulse from primary HX. Use a common tagged-size survival baseline. The [protocol tests](../../scripts/check_v1_protocol.R) verify identical tag survival with pulse factors 1 and 3 across all windows and age caps. Retain pulse, cap and mortality alternatives as diagnostics. |
| The held block is small, familiar and easy to cover. | Use log predictive scores against H0, a constant negative-binomial rate and a log-rate random walk. Keep coverage descriptive. Freeze methods and forecast outputs separately. |
| A test of the generating hypothesis alone cannot show discriminatory power. | Cross twelve generators with six distinct response families, sharing the H0/HM test. Include an intentionally incompatible positive control. |
| Close-kin predictions may be dominated by fixed schedules and the abundance anchor. | Preserve finite state weights before conditioning, after survey conditioning and after adding tags. Use the same scale draw across the two mappings. The [lock](ckmr-preregistration-lock.md) specifies estimand matching and scores. |

## Further safeguards

A net exit probability of 0.41 in the revised synthetic design accounts approximately for competing mortality. The earlier experiment with 0.28 remains reproducible. Neither geometric departure model captures all early exits. Evaluate observed exits under both extreme fates. Vary the assumed background survival of tagged animals and the size at which an excess hazard applies. Test gillnet overlap, conversion error and central-half parameter support. Keep the pulse out of the primary comparison even though the tag confounding was removed.

The protocol preserves disagreement with the data as a possible outcome. In particular, limited power against early-life effects, the unobserved 2015–20 interval, partial sampling of small animals and unknown deployment locations remain scientific limitations.

## Independent review of the empirical results

*15 December 2026 · after [Stage B](ckmr-preregistration-lock.md#5-stage-b-recorded-before-external-comparison)*

Claude Fable 5.2 reviewed a second text packet containing the locked results, selected code, tables, methods and interim synthetic findings. It did not run the analysis or inspect the later experiments. It reported no use or recollection of external close-kin results. It could check arithmetic and reasoning from the supplied material, with no independent verification of the execution environment, chronology or analyst exposure. The [technical assessment](v1-hindcast-report.md) and the following dispositions are the implementation team's work.

The review found the records useful as conditional forecasts and challenged the case for a population-wide mortality event, a particular abundance scale and a signed trend. It recommended retaining all failures, quantifying what the hypotheses assume, checking precision against wider model choices and recovering deployment-level records.

| Question from the review | Disposition |
|---|---|
| Is the decline probability largely just the weight on benign replacement? | Yes, exactly so for HA. The [decomposition](v1-diagnostics/background.csv) gives 76.3 of 82.4 percentage points from that branch in the mixture. An [annotation](ckmr-freeze/README.md#interpretation-after-independent-review) accompanies the original table. |
| Would filling the productivity gap change the probability by more than ten points? | The [graded grid](v1-diagnostics/graded.csv) lowered it by 13.7 points over 17 equal masses. Evidence for the lower endpoint fell from 7.93 to 3.23 to one after the later observations. |
| Does including a common mortality term bring every weight within a factor of two of its prior? | Yes. [Five distinguishable families](v1-diagnostics/common-event.csv) had weights between 0.148 and 0.243, each starting at 0.20. [Separate transfer checks](v1-diagnostics/event-transfer.csv) found little support for the shared event over independent excesses. One year of tag data cannot establish a persistent background rate or rule out a tag effect. |
| Does timing drive the event comparison? | Yes. The joint weight on HA and HX was 0.804 under year-round excess and 0.975 across the three windows. The January windows were informed by death dates. They were specified before fitting annual catches. The test with year-round excess rejects both fixed-law fits. |
| Are the dispersions constrained by the endpoints? | The [extension](v1-diagnostics/README.md#additional-fits) receives meaningful weight at both new levels. Varying the count and mark laws changes rejection and predictive scores. Keep the original scores and distinguish the tag discrepancy in non-event families from the smaller combined discrepancies in HA and HX. |
| Is the conversion sensitivity inactive? | The [cell and timing audit](v1-diagnostics/oxygen-conversion.csv) finds 68 altered mid-depth and deep cells. Hatching changes immediately, too late to affect mature numbers in the last November census. HQ responds through survey availability. |
| Is the external prediction overprecise? | The reported survival interval is conditional on longevity. Add the separate 0.591–0.676 range of HA and HX medians, the anchor's share of log-scale variance and the tiny trend mass just above one. Keep the definitions, uncertainty rules and all matched predictions. |
| Could the added calibration controls hide an interim decision? | Publish the [interim results](v1-audit/calibration-interim.csv), controls and the original 600 cases separately. Record the exact size, seed range and tie handling for a [second experiment](v1-review-experiments.md#independent-calibration-replication-specified-after-the-first-800-histories) before running it. Neither study changes a forecast. |

Two details needed correction in our interpretation of the review. First, HQ can generate an expected sixfold annual catch-rate increase. The [central expectation range](v1-audit/diagnostic-ranges.csv) reaches 1.95 for HX and 179.67 for HQ. Even HQ struggles with the *change in the seasonal ratio*. Second, the log probability of a joint count, size and site observation cannot be compared directly with that of count and size alone. The site likelihood adds a response. The unknown effort distribution limits interpretation of the repeated WHA discrepancy.

We adopted the recommendation to examine the original deployments. The [next design](v1-survey-design.md) tests common support and informative sampling before any interpretation. We have not adopted a proposed fixed log-score advantage on the single known three-year block as a decision rule. Predictive skill should be assessed across multiple defensible units with uncertainty and realistic simple comparators. Matched external outcomes may test some demographic quantities but will not identify responses to a particular management action. The [pre-reveal record](ckmr-preregistration-lock.md#5-stage-b-recorded-before-external-comparison) identifies the primary comparisons, exposure disclosures and public deposit times.

## Independent review of the transition to individuals and future exposure

*15 December 2026 · after the station substitution results*

Claude Fable 5.2 reviewed a third supplied text packet with the handoff, equations, profile selection, paired population design and results, zone diagnostic, parts of the historical and physical code and information about earlier work. The reviewer had no tools, external outcomes or raw workbooks. It did not run the code or see all helpers or the full numerical tables. The first request ended without a returned review. The completed review used a shorter packet with the subsequent zone breakdown. Only that response contributed here.

The reviewer recommended holding prospective management and release comparisons. It challenged the initial emphasis on a 5% difference at one juvenile response setting and questioned the interpretation of the decline at the single deep WHA station. The substitution changes which stations contribute, how observations are paired, the aggregation across dates and the sampled depths. The mathematical contrast restriction in O1–O4 is only part of the difference from measured profiles. Its impact under a projection that retains historical means cannot quantify the full discrepancy. The limited cases with reversed zone order at matched stations provide weak evidence for the fixed ratio.

The review also identified a possible silent default in reading state parameters, limited maturity tests, differing event origins, the treatment of stable starts, and the changing physical meaning of transfer efficiency and oxygen demand. It proposed a deterministic [follow-up design](v1-oxygen/exposure-design.md) for exposure sensitivity and asked which measurements represent habitat used by juveniles and where females deposit eggs. We adopted that direction. No rescue threshold, abundance-scaled stochastic risk or policy ordering follows from the replays.

### Response to the transition review

- [Transfer checks](v1-handoff/README.md#follow-up-to-independent-review) now require all biological inputs explicitly and independently propagate mature animals in every sex, age, zone and month. The January and November event origins are retained and documented. The comparison verifies means. Retain the stable restart for sensitivity alongside reconstructed starts. The last 17 months at the two active depths comprise 34 direct and 68 converted cells.
- [Physical tests](v1-oxygen/README.md#4-what-else-changes-when-the-demand-assumption-changes) establish how the demand definition changes the assumed mixing time, when efficiency could count losses twice and how the model treats extra oxygen above the local load. The physical inventory and habitat exposure require separate checks.
- [Exposure tests](v1-oxygen/sensitivity/README.md) isolate the steps of station selection and the response to each depth, zone and season. In the reference juvenile case, the main difference appears when shallow sites drop out of the same-day paired sample. Even one alternative Table Head station changes the reference endpoint more than switching the two WHA profiles. No site gives a consistent priority across the response curves. The original mid-layer coefficient partly determines the effect of a change there. We followed with a separate [control](v1-oxygen/sensitivity/depth-design.md) changing both layers together.
- [Evidence on eggs](v1-oxygen/eggs.md) distinguishes field finds, captive laying and an assessment from empty cases. A shallow-water possibility lies outside the two active layers in the historical model. The [survey analysis](v1-survey-design.md) and stage-specific habitat evidence take precedence over a stochastic population projection using the current assumptions.

### Independent check of the exposure results

*15 December 2026 · after the three-panel experiment and depth control*

Claude Fable 5.2 checked a fourth text packet containing the detailed exposure results, proposed source correction, both trawl histograms as derived counts, the designs and the relevant projection and summary code. It had no tools, raw publications, full output matrices or external outcomes. Its checks consisted of reading the methods and recomputing quantities available in the packet. It confirmed the trawl arithmetic, the layer contributions it could reconstruct and the coefficient ratio. It asked for a more conditional interpretation.

We now distinguish the largest response anywhere in each season from a local seasonal comparison, specify the units and relative magnitude of the gap and explain why the station substitution and one-season perturbation differ in scope. The trawl note covers variation within deep water and uncertainty beyond the discrepancy in counts. The two shallow field eggs were classified from yolks, without subsequent evidence of embryos.

Two issues bear directly on interpreting the warm-season result. The model has no seasonal change in the juvenile dose curve, and perturbations late in the decade may have little or no time to affect the mature census. We adopted an [exploratory timing and egg-depth control](v1-oxygen/sensitivity/timing-design.md) to separate these effects. We continue to withhold advice on the allocation of sampling effort and on interventions.

### Response to the exposure review

The implementation team completed the [timing checks](v1-oxygen/sensitivity/timing/README.md) after the fourth review. The annual-mean control retained a smaller warm-season advantage in every juvenile setting. Exchanging half-years reversed all 270 contrasts. The measured pattern depends on when the exposures occur and the calendar of the population model. The juvenile curve has no seasonal physiology.

The early years dominate the egg result. No egg survival change after December 2020 can affect the chosen mature endpoint. The leading season for eggs changes with the assumed depth of deposition. We therefore retain both seasons and the shallow-habitat question, and would test recent conditions against corresponding cohorts at ages they could have reached. The numerical results were produced after the fourth review. A summary was included in the fifth packet below.

### Independent check of the duration bounds

*15 December 2026 · after the full duration grid and before the final report*

Claude Fable 5.2 received the [corrected design](v1-effort-design.md), the main calculation and support functions, the survey design note, the six margins, the 15 chronological ratios and thresholds, the two finite-cap concave sensitivities and a summary of the timing analysis. This review used supplied text alone. It did not examine the original publications or execute code. It did not include the enumeration script, the later sufficient-count shortcut, the positive-minimum extension or any real deployment records.

The reviewer independently recovered the three 2022 thresholds, both limits for the 2023 to 2022 comparison under a two-hour cap, the 2014 minimum of 61 longer sets and several other limits. It highlighted three important qualifications. Only the 2022 maximum constrains the lower bounds for subsequent years. The limiting allocation can require durations approaching zero. A delay before capture or declining efficacy would fall outside the shape restrictions. We made these explicit and added [positive minimum times](v1-effort/minimum.csv), including the suggested 30 minutes. We also corrected a code comment and left the threshold blank in the one pair where no duration spread is required.

Two details merited direct tests. The allocation attaining the lower bound for 2023 is more extreme than needed for a reversal. A [constructed example](v1-effort/README.md#what-the-extremes-require) produces a reversal with positive durations and a later mean of 1.84 hours. Also, increasing the permitted maximum across all 2025 sets to 2.01 hours permits parity with 2024 in the calculation. A single 2025 set just over two hours cannot do so if all the others remain within the limit. That exceptional set would need to reach 4.46 hours.

The [effort review](v1-survey-design.md) now distinguishes an input with no outcomes from a sampling protocol independent of catch. The June 2026 report's definition of soak, dataset filters and changes between versions require reconciliation. A local function summarises the filtered and excluded durations. In the timing appendix the reviewer stressed that a modelled mature census on 1 January 2024 is a different outcome from mixed-age survey catches through 2025. The lack of contribution from late egg exposures to that census is imposed by age and endpoint constraints. The duration analysis does not transfer support to an oxygen mechanism.
