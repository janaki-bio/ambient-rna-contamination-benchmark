#!/usr/bin/env bash
# Phase 4b step 6c + 6d (docs/phase4b_design.md B): write the method step
# lists for the equal-contamination data for scripts/run_steps.sh
# (2026-10-14).
#   6c_methods.txt  analysis/04_methods_sample.R (the 7 atlas methods: none,
#                   OSCA x 3, SoupX automatic, SoupX marker-guided, DecontX;
#                   one process per unit), STOP_ON_FAIL=1 (04z found every
#                   default soup range ok, so any method failure is
#                   unexpected and stops the run)
#   6d_fastcar.txt  analysis/04b_fastcar_sample.R, PRIMARY (all units), then
#                   SECONDARY, then RECOMMENDED; one variant per process
# Units (77 per list): eq_c6_f0.05 SEED=1-5 x all 11 samples (groups
# "both": no f0 reuse), eq_null_c6_f0.05 x 11 and null_f0 x 11 with SEED=0.
# Every step carries DONE_FILE = its CSV (written last, atomically), so a
# rerun of a list skips only finished units.
# Usage (project root): bash scripts/make_eq_steps.sh

set -eu
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root"; exit 2; }
OUT=results/04b_eq/steps
mkdir -p "$OUT"
SAMPLES="16 33 34 35 24 25 28 17 29 36 37"

units() {   # -> "seed scenario sample" lines
  for seed in 1 2 3 4 5; do for s in $SAMPLES; do echo "$seed eq_c6_f0.05 $s"; done; done
  for sc in eq_null_c6_f0.05 null_f0; do for s in $SAMPLES; do echo "0 $sc $s"; done; done
}

{
  echo "# Phase 4b step 6c: 7 atlas methods on the equal-contamination data (77 units)"
  units | while read -r seed sc s; do
    echo "meth_s${seed}_${sc}_$s analysis/04_methods_sample.R SEED=$seed SCENARIO=$sc SAMPLE=$s STOP_ON_FAIL=1 DONE_FILE=results/04_methods/seed$seed/$sc/sample$s.csv"
  done
} > "$OUT/6c_methods.txt"

{
  echo "# Phase 4b step 6d: FastCAR on the equal-contamination data, PRIMARY then SECONDARY then RECOMMENDED (3 x 77 units)"
  for v in primary secondary recommended; do
    units | while read -r seed sc s; do
      echo "fc_${v}_s${seed}_${sc}_$s analysis/04b_fastcar_sample.R SEED=$seed SCENARIO=$sc SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed$seed/$sc/sample$s.csv"
    done
  done
} > "$OUT/6d_fastcar.txt"

for f in 6c_methods 6d_fastcar; do
  printf "%-12s %4d steps\n" "$f" "$(grep -vc '^#' "$OUT/$f.txt")"
done
