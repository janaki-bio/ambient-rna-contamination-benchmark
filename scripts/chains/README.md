# Original step lists and chain scripts

The step lists and chain scripts written by hand for the original runs, kept unchanged. How they fit into a rerun is in [`scripts/README.md`](../README.md).

**Paths.** Each file keeps the path it had under `results/`: `scripts/chains/<path>` was `results/<path>`. The decision log cites them by their `results/` path.

**Running them.** Step lists run in place with `bash scripts/run_steps.sh scripts/chains/<path> <log folder>`, from any directory, because every path in them is relative to the project root. `04b_mm/diag/run_each.sh` runs each line of a list as its own `run_steps.sh` call, so one failing step does not stop the rest; run it from the project root. The two `run_chain.sh` scripts find the project root from their own location, so they only work from their original folders (`results/04b_eqcp/`, `results/04b_matched/`); `docs/REPRODUCE.md` gives equivalent commands.

## Which files a rerun needs

`docs/REPRODUCE.md` uses 19 of the files here. The other 22 are records
only: they document how the original runs were split, resumed, timed or
regression-tested, and the decision log cites them, but a fresh rerun does
not need them.

| Records only | What they record |
| --- | --- |
| `04_grid/steps/de_grid.txt`, `seed1_methods_rest.txt`, `seed3_methods.txt`, `seed5_methods.txt` | The original primary-grid runs, split by seed; a rerun uses `scripts/reproduce_seed.sh` |
| `04_report/steps/de_detail_s1.txt`, `de_detail_rest.txt` | The per-gene DE detail run in two parts; a rerun uses `de_detail.txt` |
| `04_sens/steps/soupx_timing.txt` | A timing run for the SoupX soup-range set |
| `04_sens/steps/stage_group_regress.txt`, `04b_de/steps/8_0_regression.txt`, `04b_mm/regression/steps.txt` | Regression checks that re-ran earlier steps after code changes |
| `04b_de/steps/8_0_rerun_null.txt` | A second run of the null step of the regression check (step 8.0) |
| `04b_mm/diag/steps_7b_remaining.txt` | The mismatch checks left after a stop |
| `05_dev/steps/2_checks_resume.txt`, `2_main_resume_chk_de.txt`, `2_main_resume_summary.txt`, `2_rerun_sets.txt` | Resumed and repeated Phase 5 runs |
| `checks/04b_refactor/steps/r0.txt`, `r1.txt`, `r1_units_rerun.txt` | The before-and-after records of a code refactor (check `04y`) |
| `checks/04u_fastcar_feasibility/steps.txt`, `steps_test.txt` | FastCAR feasibility runs (check `04u`) |
| `checks/safeguards/steps.txt` | Safeguard checks run before the Phase 4b runs |
