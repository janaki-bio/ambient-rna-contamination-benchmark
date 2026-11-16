#!/usr/bin/env bash
# Phase 5 step 2 (docs/phase5_design.md; docs/decision_log.md, 2026-10-23): write the
# development-input step lists for scripts/run_steps.sh.
#   2_checks.txt   regressions of 04_methods_sample.R (atlas; data without
#                  the new options; data with S2_OUT=1 RECORD_TOOL_FAILURES=1),
#                  signal determinism and identity with check 05a
#   2_first5.txt   the first 5 S2 signal units (seed 1 f0 16, 33, 34, 35, 24;
#                  timed before the rest)
#   2_main.txt     2a: data-cluster SoupX automatic / marker-guided / DecontX
#                  on the 168 mm units (S2_OUT=1, RECORD_TOOL_FAILURES=1);
#                  2b: signals on the other 469 units (primary grid and eq
#                  with S2, mm without; mm after 2a); 2c: DE of the mm units
#                  with data clusters (scenario-truth classes), DE identity
#                  check, step-2 summary
# Every unit step carries DONE_FILE = its CSV (written last, atomically).
# Usage (project root): bash scripts/make_05_step2_steps.sh

set -eu
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root"; exit 2; }
OUT=results/05_dev/steps
mkdir -p "$OUT"
SAMPLES="16 33 34 35 24 25 28 17 29 36 37"
PRIM_FPOS="c1_f0.02 c1_f0.05 c1_f0.10 c6_f0.02 c6_f0.05 c6_f0.10 c6_f0.20"
MM="mm_w0.00_c6_f0.10 mm_w0.25_c6_f0.10 mm_w0.75_c6_f0.10 mm_w1.00_c6_f0.10 mm_w0.25_c6_f0.05 mm_w0.75_c6_f0.05"
M=analysis/04_methods_sample.R
S=analysis/05_signals_sample.R
C=analysis/checks/05b_step2_checks.R
K=results/checks/05b_step2
group_b() { grep '^Group B:' "results/04_sim/seed$1/plan.txt" | sed 's/^Group B: //; s/,//g'; }
sig() {     # seed scenario sample s2
  echo "sg_s$1_$2_$3 $S SEED=$1 SCENARIO=$2 SAMPLE=$3 S2=$4 DONE_FILE=results/05_dev/signals/seed$1/$2/sample$3.csv"
}
FIRST5="16 33 34 35 24"

{
  echo "# Phase 5 step 2 checks"
  echo "c2_reg_atlas $M CLUSTERS=atlas SEED=1 SCENARIO=c6_f0.10 SAMPLE=37 OUT_DIR=$K/reg_atlas/rds RES_DIR=$K/reg_atlas/csv"
  echo "c2_chk_reg_atlas $C MODE=regress_atlas"
  echo "c2_reg_data $M CLUSTERS=data SEED=1 SCENARIO=c6_f0.10 SAMPLE=37 OUT_DIR=$K/reg_data/rds RES_DIR=$K/reg_data/csv"
  echo "c2_chk_reg_data $C MODE=regress_data"
  echo "c2_reg_s2 $M CLUSTERS=data S2_OUT=1 RECORD_TOOL_FAILURES=1 SEED=1 SCENARIO=c6_f0.10 SAMPLE=37 OUT_DIR=$K/reg_s2/rds RES_DIR=$K/reg_s2/csv"
  echo "c2_chk_reg_s2 $C MODE=regress_s2"
  echo "c2_det1 $S SEED=1 SCENARIO=f0 SAMPLE=29 S2=1 OUT_DIR=$K/det1/rds RES_DIR=$K/det1/csv"
  echo "c2_det2 $S SEED=1 SCENARIO=f0 SAMPLE=29 S2=1 OUT_DIR=$K/det2/rds RES_DIR=$K/det2/csv"
  echo "c2_chk_det $C MODE=signals_det"
  echo "c2_chk_05a $C MODE=signals_05a"
} > "$OUT/2_checks.txt"

{
  echo "# Phase 5 step 2: first 5 S2 signal units (timing)"
  for s in $FIRST5; do sig 1 f0 "$s" 1; done
} > "$OUT/2_first5.txt"

{
  echo "# 2a: data-cluster methods on the mm units (168)"
  for seed in 1 2 3 4 5; do for sc in $MM; do for s in $(group_b "$seed"); do
    echo "dm_s${seed}_${sc}_$s $M CLUSTERS=data S2_OUT=1 RECORD_TOOL_FAILURES=1 SEED=$seed SCENARIO=$sc SAMPLE=$s DONE_FILE=results/04b_datacl/seed$seed/$sc/sample$s.csv"
  done; done; done
  echo "# 2b: signals - primary grid (S2), eq (S2), mm (no S2)"
  for seed in 1 2 3 4 5; do
    for s in $SAMPLES; do sig "$seed" f0 "$s" 1; done
    for sc in $PRIM_FPOS; do for s in $(group_b "$seed"); do sig "$seed" "$sc" "$s" 1; done; done
  done
  for seed in 1 2 3 4 5; do for s in $SAMPLES; do sig "$seed" eq_c6_f0.05 "$s" 1; done; done
  for seed in 1 2 3 4 5; do for sc in $MM; do for s in $(group_b "$seed"); do sig "$seed" "$sc" "$s" 0; done; done; done
  echo "# 2c: DE of the mm units with data clusters (scenario truth), identity check, summary"
  for seed in 1 2 3 4 5; do
    echo "de_mmdc_s$seed analysis/04_methods_de.R SEED=$seed SET=mm_datacl RES_ROOT=results/05_dev SCENARIOS=f0,c6_f0.05,c6_f0.10,${MM// /,} METHODS=none,osca_subtract,soupx_auto,soupx_hb,decontx CLUSTERS=data CLASSES=scenario_truth DONE_FILE=results/05_dev/mm_datacl/seed$seed/summary.txt"
  done
  echo "c2_chk_de $C MODE=de_identity"
  echo "c2_summary $C MODE=summary"
} > "$OUT/2_main.txt"
# The first 5 units are in 2_main.txt too; their DONE_FILE skips them there.

for f in 2_checks 2_first5 2_main; do
  printf "%-10s %4d steps\n" "$f" "$(grep -vc '^#' "$OUT/$f.txt")"
done
grep -c '^dm_' "$OUT/2_main.txt" | sed 's/^/  2a units: /'
grep -c '^sg_' "$OUT/2_main.txt" | sed 's/^/  2b units: /'
