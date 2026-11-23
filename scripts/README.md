# Scripts

Everything here runs the analysis in `analysis/` inside the `ambient-r` container. The commands for a full rerun, in order, are in [`docs/REPRODUCE.md`](../docs/REPRODUCE.md); this page explains what runs each part.

## The tools

| Script | What it does |
| --- | --- |
| `run_steps.sh` | Runs a **step list** (one analysis step per line), one container per step under a 10 GiB memory cap, stopping at the first failure; finished steps are skipped on a rerun |
| `reproduce_seed.sh` | Runs one seed of the primary grid end to end, writing its own step lists |
| `reproduce_mm_seed1.sh` | Runs seed 1 of the soup-mismatch stress test after `reproduce_seed.sh 1`, writing its own step lists (the seed-1 lines of the full lists) |
| `make_*_steps.sh` | Generators: each writes the step lists for one part of the benchmark into `results/…` |
| `poll_container_memory.sh` | Logs each step's memory use (called by `run_steps.sh`) |
| `verify_base_checks.R` | Last step of `reproduce_seed.sh`: confirms the base data passed its checks |
| `check_links.py` | Checks every link, image and section link in the markdown files; also run automatically on GitHub (`.github/workflows/checks.yml`), together with a parse check of every R, Python and shell script |
| `run_rstudio.sh` | Optional: starts RStudio in the container |

## Which step list runs each part

| Part of the benchmark | Step lists |
| --- | --- |
| Primary grid, seeds 1–5 | Written by `reproduce_seed.sh` (uses `make_grid_steps.sh`) |
| Cross-seed tables and figures | `full/grid_summary.txt` |
| Null scenario | `full/null.txt` |
| Recovery without contamination | `full/recovery.txt` |
| Sensitivity sets | `chains/04_sens/steps/sets.txt`, `sets_123.txt`, `stage_group.txt`, `check_04r.txt`, `soupx_range_de.txt` |
| SoupX soup-range runs | Written by `make_soupx_range_steps.sh` |
| FastCAR | Written by `make_fastcar_steps.sh` |
| Data-derived clusters | Written by `make_datacl_steps.sh` |
| Equal contamination | `chains/04b_eq/steps/6a_generate.txt`, `6b_checks.txt`; then `6c_methods.txt`, `6d_fastcar.txt` written by `make_eq_steps.sh` |
| Composition mismatch | Written by `make_mm_steps.sh`; the checks run through `chains/04b_mm/diag/run_each.sh` |
| Stress-test DE | `chains/04b_de/steps/8_1_de.txt` |
| Judged statements | `full/statements.txt` |
| Common-profile control | Written by `make_eqcp_steps.sh` |
| Recovery at matched error | `chains/04b_matched/steps/e_refit.txt`, `e_analyse.txt` |
| Phase 4 report data | `chains/04_report/steps/de_detail.txt`, then `full/report_pack.txt` |
| Phase 5 diagnostic (optional) | `2_checks.txt`, `2_main.txt` written by `make_05_step2_steps.sh`; then `chains/05_dev/steps/3_eq_datacl.txt`, `3a_depth.txt`, `3a_tables.txt`, `3b_single.txt`, `3c_candidates.txt` |

`chains/` holds the original step lists and `full/` the ones written afterwards; their READMEs say where each came from. Where each run writes its outputs and logs is listed in the decision log's ["Where results/ files come from"](../docs/decision_log.md#where-results-files-come-from).
