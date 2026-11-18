# Hand-written step lists and chain scripts

Records of the step lists and chain scripts that were written by hand
(not by a `scripts/make_*_steps.sh` generator) and used for the runs
cited in the decision log. Each file keeps the path it had under
`results/`: `scripts/chains/<path>` was `results/<path>`.

- Step lists are inputs to `scripts/run_steps.sh`
  (`<tag> <script> KEY=VAL ...`, one step per line).
- `04b_eqcp/run_chain.sh` and `04b_matched/run_chain.sh` ran their step
  lists in order with `scripts/run_steps.sh`, stopping at the first list
  that failed; `04b_mm/diag/run_each.sh` ran each line of a list as its
  own `scripts/run_steps.sh` call, so a failing step did not stop the
  rest.

**Rerunning.** The step lists can be run where they are: every path in
them is relative to the project root, and `scripts/run_steps.sh` moves to
the root before running, so
`bash scripts/run_steps.sh scripts/chains/<path> <log folder>` works from
any directory. `04b_mm/diag/run_each.sh` also works in place, run from the
project root. The two `run_chain.sh` scripts are the exception: they find
the project root from their own location, so they only work from their
original folders, `results/04b_eqcp/` and `results/04b_matched/`. The
reproduction guide (`docs/REPRODUCE.md`) gives equivalent commands that
run from the project root.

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
