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
