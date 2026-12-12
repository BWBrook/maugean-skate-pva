# Maugean skate PVA

Build a public-data population viability analysis for *Zearaja maugeana*
and use it to expose general gaps in OpenPVA. [STATE.md](STATE.md) records
the current phase and approvals. Follow [the study plan](docs/plan.md).

Keep `archive/` read-only and ignored. Publish attributed synthesis and
derived public tables only. Exclude copyrighted sources, unpublished partner
data and sensitive locations. Distinguish estimates, dated inputs, expert
judgement and uncertainty. Bind model inputs directly to
`data/parameter-evidence.csv` and `data/vital-rates.csv`.

Keep species code here. Do not edit OpenPVA from this project. Prototype
missing processes locally with `pva_process()` or `step_process()` against
the agreed baseline. Record general gaps, biological rationale, workaround,
minimal R example and priority in [the backlog](docs/openpva-v2.5-backlog.md).

Obtain independent OpenAI and Anthropic review of evidence, parameters and
lifecycle design before heavy simulation. Verify lifecycle timing, strict
cohort reconciliation, applicable life-table checks and fixed-seed parallel
parity. Report Monte Carlo error and structural uncertainty separately.
Audit hindcasts, scenarios and sensitivity results independently across labs.
Barry initiates any paper or policy brief.

Update `STATE.md` at phase changes. Ignore large generated outputs. Before
pushing, scan staged changes with Gitleaks and check tracked files for local
paths, internal hostnames and IPs.
