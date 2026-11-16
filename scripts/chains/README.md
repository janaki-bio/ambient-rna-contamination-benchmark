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

The scripts and lists refer to the `results/` locations they were run
from; to rerun one, copy it back to that path first.
