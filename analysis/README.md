# Analysis scripts

R scripts for every phase of the project. Each script's header gives its purpose, inputs, outputs and an example `docker run` command; `scripts/run_steps.sh` runs them in the container (see [`scripts/README.md`](../scripts/README.md)).

## How the script names map to the reports

| Scripts | Part of the project | Report |
| --- | --- | --- |
| `00_` | Environment check (Phase 1) | – |
| `01_` | Reproducing the OSCA example (Phase 2) | [Phases 2–3](../docs/reports/phase2-3_report.md) |
| `02_`, `02a_` | First SoupX comparison (Phase 3) | [Phases 2–3](../docs/reports/phase2-3_report.md) |
| `04_`, `sim_helpers.R`, `soupx_helpers.R` | Main benchmark (Phase 4) | [Main report](../docs/reports/phase4_report.md), sections 1–8 |
| `04b_` | Stress tests (Phase 4b) | [Main report](../docs/reports/phase4_report.md), section 9 |
| `05_`, `05c_` | Warning diagnostic (Phase 5) | [Diagnostic report](../docs/reports/phase5_report.md) |

Section 8 of the main report and section 9 of the diagnostic report list which script produces each result.

## Checks

[`checks/`](checks/) holds the scripts that tested design choices, validated the simulation and guarded runs; [its README](checks/README.md) lists each one with the question it answered. Check names work differently: the number is the phase and the letter is the order the check was written, so `checks/04b_…` is the second Phase 4 check, not part of Phase 4b.
