#!/usr/bin/env bash
# Phase 4b step 3 (docs/phase4b_design.md section A): write the FastCAR step
# lists for scripts/run_steps.sh (2026-10-11).
#   3a_seed1.txt     seed 1: PRIMARY (all units), then SECONDARY, then RECOMMENDED
#   3b_seeds2to5.txt seeds 2-5: PRIMARY (all units), then SECONDARY, then RECOMMENDED
#   3c_oracle.txt    oracle-informed cutoff demonstration: seed 1, f0 + c = 6
# Units per seed: f0 x 11 samples + each f > 0 scenario x the group B samples
# (group A reuses f0). Group B is read from results/04_sim/seed<k>/plan.txt.
# Every step carries DONE_FILE = its final CSV (written last, atomically), so
# a rerun of the list skips only finished units.
# Usage (project root): bash scripts/make_fastcar_steps.sh

set -eu
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root"; exit 2; }
OUT=results/04b_fastcar/steps
mkdir -p "$OUT"
SAMPLES="16 33 34 35 24 25 28 17 29 36 37"
SCEN_FPOS="c1_f0.02 c1_f0.05 c1_f0.10 c6_f0.02 c6_f0.05 c6_f0.10 c6_f0.20"

group_b() { grep '^Group B:' "results/04_sim/seed$1/plan.txt" | sed 's/^Group B: //; s/,//g'; }

units() {   # seed, scenario list -> "scenario sample" lines
  local seed=$1; shift
  for sc in "$@"; do
    if [[ $sc == f0 ]]; then for s in $SAMPLES; do echo "$sc $s"; done
    else for s in $(group_b "$seed"); do echo "$sc $s"; done; fi
  done
}

step() {    # variant seed scenario sample
  local v=$1 seed=$2 sc=$3 s=$4
  echo "fc_${v}_s${seed}_${sc}_${s} analysis/04b_fastcar_sample.R SEED=$seed SCENARIO=$sc SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed$seed/$sc/sample$s.csv"
}

{
  echo "# Phase 4b step 3a: FastCAR seed 1, PRIMARY then SECONDARY then RECOMMENDED"
  for v in primary secondary recommended; do
    units 1 f0 $SCEN_FPOS | while read -r sc s; do step "$v" 1 "$sc" "$s"; done
  done
} > "$OUT/3a_seed1.txt"

{
  echo "# Phase 4b step 3b: FastCAR seeds 2-5, PRIMARY (all) then SECONDARY then RECOMMENDED"
  for v in primary secondary recommended; do
    for seed in 2 3 4 5; do
      units "$seed" f0 $SCEN_FPOS | while read -r sc s; do step "$v" "$seed" "$sc" "$s"; done
    done
  done
} > "$OUT/3b_seeds2to5.txt"

{
  echo "# Phase 4b step 3c: oracle-informed cutoff demonstration (not a best case), seed 1, f0 + c = 6"
  units 1 f0 c6_f0.02 c6_f0.05 c6_f0.10 c6_f0.20 | while read -r sc s; do step oracle_informed 1 "$sc" "$s"; done
} > "$OUT/3c_oracle.txt"

for f in 3a_seed1 3b_seeds2to5 3c_oracle; do
  printf "%-14s %4d steps\n" "$f" "$(grep -vc '^#' "$OUT/$f.txt")"
done
