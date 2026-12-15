# Independent V1 methods review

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
