#!/usr/bin/env bash
# Phase 4b step 4 (docs/phase4b_design.md D): write the data-cluster step
# lists for scripts/run_steps.sh (2026-10-12). Each step runs
# analysis/04_methods_sample.R with CLUSTERS=data on one sample of one
# scenario (SoupX automatic, SoupX marker-guided, DecontX with Seurat
# clusters; outputs in data/intermediate/04b_datacl/, results/04b_datacl/).
#   4_checks.txt     regression (atlas mode = Phase 4), 04t reproduction
#                    (seed 1 f0 samples 29, 37: grid units), determinism
#   4a_seed1.txt     seed 1 (53 units)
#   4b_seeds2to5.txt seeds 2-5 (198 units)
# Units per seed: f0 x 11 samples + each f > 0 scenario x the group B samples
# (group A reuses f0). Every grid step carries DONE_FILE = its CSV (written
# last, atomically), so a rerun of the list skips only finished units.
# Usage (project root): bash scripts/make_datacl_steps.sh

set -eu
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root"; exit 2; }
OUT=results/04b_datacl/steps
mkdir -p "$OUT"
SAMPLES="16 33 34 35 24 25 28 17 29 36 37"
SCEN_FPOS="c1_f0.02 c1_f0.05 c1_f0.10 c6_f0.02 c6_f0.05 c6_f0.10 c6_f0.20"
M=analysis/04_methods_sample.R
C=analysis/checks/04x_datacl_checks.R
K=results/checks/04b_datacl

group_b() { grep '^Group B:' "results/04_sim/seed$1/plan.txt" | sed 's/^Group B: //; s/,//g'; }

units() {   # seed, scenario list -> "scenario sample" lines
  local seed=$1; shift
  for sc in "$@"; do
    if [[ $sc == f0 ]]; then for s in $SAMPLES; do echo "$sc $s"; done
    else for s in $(group_b "$seed"); do echo "$sc $s"; done; fi
  done
}

step() {    # seed scenario sample
  echo "dc_s$1_$2_$3 $M CLUSTERS=data SEED=$1 SCENARIO=$2 SAMPLE=$3 DONE_FILE=results/04b_datacl/seed$1/$2/sample$3.csv"
}

{
  echo "# Phase 4b step 4 checks: regression (atlas), 04t reproduction, determinism"
  echo "dc_reg_atlas $M CLUSTERS=atlas SEED=1 SCENARIO=c6_f0.10 SAMPLE=37 OUT_DIR=$K/regress/rds RES_DIR=$K/regress/csv"
  echo "dc_chk_regress $C MODE=regress"
  step 1 f0 29
  step 1 f0 37
  echo "dc_chk_repro $C MODE=repro"
  echo "dc_det1 $M CLUSTERS=data SEED=1 SCENARIO=c6_f0.10 SAMPLE=37 OUT_DIR=$K/det1/rds RES_DIR=$K/det1/csv"
  echo "dc_det2 $M CLUSTERS=data SEED=1 SCENARIO=c6_f0.10 SAMPLE=37 OUT_DIR=$K/det2/rds RES_DIR=$K/det2/csv"
  echo "dc_chk_det $C MODE=determinism"
} > "$OUT/4_checks.txt"

{
  echo "# Phase 4b step 4a: data clusters, seed 1"
  units 1 f0 $SCEN_FPOS | while read -r sc s; do step 1 "$sc" "$s"; done
} > "$OUT/4a_seed1.txt"

{
  echo "# Phase 4b step 4b: data clusters, seeds 2-5"
  for seed in 2 3 4 5; do
    units "$seed" f0 $SCEN_FPOS | while read -r sc s; do step "$seed" "$sc" "$s"; done
  done
} > "$OUT/4b_seeds2to5.txt"

for f in 4_checks 4a_seed1 4b_seeds2to5; do
  printf "%-14s %4d steps\n" "$f" "$(grep -vc '^#' "$OUT/$f.txt")"
done
