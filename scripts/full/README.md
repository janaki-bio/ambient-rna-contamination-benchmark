# Step lists for the full benchmark

Step lists for `scripts/run_steps.sh` used by the README's "Running the
full benchmark" where no original list exists:

- `grid_summary.txt`, `statements.txt`, `report_pack.txt`: one step
  each. In the original runs these steps were run on their own or as
  the last line of a larger list.
- `null.txt`, `recovery.txt`: rebuilt on 2026-11-15 from the logs of the
  original runs (`results/04_null/logs/`, `results/04_recovery/logs/`,
  2026-10-04), whose lists were not kept. Tags and order are as logged;
  the parameters follow from the tags and the scripts' headers. Both need
  the plans (null) or planted layers (recovery) of seeds 1-5.

Original step lists are in `scripts/chains/`. How all the step lists fit together: [`scripts/README.md`](../README.md).
