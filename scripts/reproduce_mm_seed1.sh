#!/usr/bin/env bash
# Reproduce seed 1 of the composition-mismatch stress test (Phase 4b part C;
# Phase 4 report section 9.3), with the existing scripts and
# scripts/run_steps.sh. Seed 1 is the seed with stored reference outputs
# (reference/mm_seed1/md5.txt).
#
# Prerequisite: seed 1 of the primary grid (bash scripts/reproduce_seed.sh 1),
# which provides the base data, plan, planted layer, the c6_f0.05 and
# c6_f0.10 anchor files and the seven methods on f0, c6_f0.05 and c6_f0.10.
#
# Every step line below is the seed-1 line of a full-benchmark step list:
#   1. FastCAR on f0, c6_f0.05 and c6_f0.10 (lines of results/04b_fastcar/
#      steps/3a_seed1.txt, written by scripts/make_fastcar_steps.sh);
#   2. 7a: generate the six mismatch scenario files for the group B samples
#      (scripts/make_mm_steps.sh);
#   3. 7b: the 04z qref step (line 2 of scripts/chains/04b_eq/steps/
#      6b_checks.txt; writes q_own.rds, which the 04zb qref check compares
#      with), then the 04zb checks: qref, the 36 seed-1 units and the two
#      regenerations make_mm_steps.sh assigns to seed 1 (scenarios 1 and 6).
#      The 04zb summary step needs all five seeds and is left out;
#   4. 7c: the seven atlas methods on the mismatch data; tool failures are
#      recorded in each unit's CSV and the list continues (frozen 4b rule);
#   5. 7d: FastCAR on the mismatch data, PRIMARY, SECONDARY, RECOMMENDED;
#   6. DE and scoring for both mismatch scoring sets (de_mma_s1, de_mmt_s1
#      from scripts/chains/04b_de/steps/8_1_de.txt).
# FastCAR lists run with ALLOW_EXIT=137 (a step killed at the 10 GiB cap is
# recorded as a tool failure), as in the original runs.
#
# Usage (from anywhere; runs from the project root):
#   bash scripts/reproduce_mm_seed1.sh
# About 6.5 hours on a 6-core machine and 4.5 GB of disk beyond the seed-1
# run. Re-running after an interruption resumes (DONE_FILE in run_steps.sh);
# the 04zb checks always rerun.
# Image: $IMAGE if set, else ambient-r:0.5.
# Step lists and per-step logs go to results/reproduce/mm_seed1/.
# Check the outputs with:  md5sum -c reference/mm_seed1/md5.txt

set -euo pipefail
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root: $PWD"; exit 2; }
export IMAGE="${IMAGE:-ambient-r:0.5}"
docker image inspect "$IMAGE" > /dev/null 2>&1 || { echo "Docker image $IMAGE not found (build it first; see docs/REPRODUCE.md)"; exit 2; }
[[ -f results/04_methods/seed1/summary.txt ]] || { echo "Seed 1 of the primary grid is missing: run bash scripts/reproduce_seed.sh 1 first"; exit 2; }

OUT=results/reproduce/mm_seed1
SD=$OUT/steps
LD=$OUT/logs
mkdir -p "$SD" "$LD"
SAMPLES="16 33 34 35 24 25 28 17 29 36 37"
SCEN=(mm_w0.00_c6_f0.10 mm_w0.25_c6_f0.10 mm_w0.75_c6_f0.10 mm_w1.00_c6_f0.10 mm_w0.25_c6_f0.05 mm_w0.75_c6_f0.05)
K=analysis/checks/04zb_mm_checks.R
start=$(date +%s)

# Group B of seed 1, as make_fastcar_steps.sh reads it (plan.txt) and as
# make_mm_steps.sh reads it (the plan rds).
GB_TXT=$(grep '^Group B:' results/04_sim/seed1/plan.txt | sed 's/^Group B: //; s/,//g')
GB=$(docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$PWD":/home/rstudio/project -w /home/rstudio/project "$IMAGE" \
  Rscript -e "source('analysis/sim_helpers.R'); cat(readRDS(plan_file(1))\$group_B)")
[[ -n "$GB" ]] || { echo "No group B for seed 1"; exit 1; }
for s in $GB; do for a in c6_f0.10 c6_f0.05; do
  f=data/intermediate/04_sim/seed1/$a/sample$s.rds
  [[ -f "$f" ]] || { echo "Missing anchor file $f (run scripts/reproduce_seed.sh 1 first)"; exit 1; }
done; done

units() { for sc in "${SCEN[@]}"; do for s in $GB; do echo "$sc $s"; done; done; }

# ---- 1: FastCAR on the scenarios the mismatch scoring also uses ---------------
{
  echo "# FastCAR seed 1 on f0, c6_f0.05, c6_f0.10 (subset of make_fastcar_steps.sh 3a_seed1.txt)"
  for v in primary secondary recommended; do
    for s in $SAMPLES; do
      echo "fc_${v}_s1_f0_${s} analysis/04b_fastcar_sample.R SEED=1 SCENARIO=f0 SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed1/f0/sample$s.csv"; done
    for sc in c6_f0.05 c6_f0.10; do for s in $GB_TXT; do
      echo "fc_${v}_s1_${sc}_${s} analysis/04b_fastcar_sample.R SEED=1 SCENARIO=$sc SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed1/$sc/sample$s.csv"; done; done
  done
} > "$SD/1_fastcar_inputs.txt"

# ---- 2: 7a generate ------------------------------------------------------------
{
  echo "# 7a seed 1: generate the composition-mismatch scenario files (group B)"
  units | while read -r sc s; do
    echo "gen_s1_${sc}_$s analysis/04_sim_generate.R SEED=1 LAYER=$sc SAMPLE=$s DONE_FILE=results/04_sim/seed1/$sc/sample$s.csv"; done
} > "$SD/2_7a_generate.txt"

# ---- 3: 7b checks (scenario i is regenerated on seed (i mod 5) + 1, its
# i-th group B sample, cycling; seed 1 gets i = 0 and 5) ----------------------
read -ra g <<< "$GB"
{
  echo "# 7b seed 1: 04z qref, then 04zb checks (qref, 36 units, 2 regenerations; no summary)"
  grep -E '^eqchk_qref ' scripts/chains/04b_eq/steps/6b_checks.txt
  echo "mmchk_qref $K LAYER=qref"
  units | while read -r sc s; do echo "mmchk_s1_${sc}_$s $K LAYER=mm SEED=1 SCENARIO=$sc SAMPLE=$s"; done
  for i in "${!SCEN[@]}"; do
    (( i % 5 == 0 )) || continue
    s=${g[$(( i % ${#g[@]} ))]}; sc=${SCEN[$i]}
    echo "mmchk_repro_s1_${sc}_$s $K LAYER=reproduce REPRO_LAYER=$sc SEED=1 SAMPLE=$s"
  done
} > "$SD/3_7b_checks.txt"

# ---- 4: 7c methods -------------------------------------------------------------
{
  echo "# 7c seed 1: 7 atlas methods on the mismatch data (group B; tool failures recorded, list continues)"
  units | while read -r sc s; do
    echo "meth_s1_${sc}_$s analysis/04_methods_sample.R SEED=1 SCENARIO=$sc SAMPLE=$s DONE_FILE=results/04_methods/seed1/$sc/sample$s.csv"; done
} > "$SD/4_7c_methods.txt"

# ---- 5: 7d FastCAR -------------------------------------------------------------
{
  echo "# 7d seed 1: FastCAR on the mismatch data, PRIMARY then SECONDARY then RECOMMENDED"
  for v in primary secondary recommended; do
    units | while read -r sc s; do
      echo "fc_${v}_s1_${sc}_$s analysis/04b_fastcar_sample.R SEED=1 SCENARIO=$sc SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed1/$sc/sample$s.csv"; done
  done
} > "$SD/5_7d_fastcar.txt"

# ---- 6: DE and scoring -----------------------------------------------------------
{
  echo "# 8.1 seed 1: DE and scoring for both mismatch scoring sets (lines of scripts/chains/04b_de/steps/8_1_de.txt)"
  grep -E '^de_mm[at]_s1 ' scripts/chains/04b_de/steps/8_1_de.txt
} > "$SD/6_de.txt"

for f in "$SD"/*.txt; do printf "%-22s %4d steps\n" "$(basename "$f")" "$(grep -vc '^#' "$f")"; done

# ---- run, in order ------------------------------------------------------------------
ALLOW_EXIT=137 bash scripts/run_steps.sh "$SD/1_fastcar_inputs.txt" "$LD/1_fastcar_inputs"
bash scripts/run_steps.sh "$SD/2_7a_generate.txt" "$LD/2_7a_generate"
bash scripts/run_steps.sh "$SD/3_7b_checks.txt"   "$LD/3_7b_checks"
bash scripts/run_steps.sh "$SD/4_7c_methods.txt"  "$LD/4_7c_methods"
ALLOW_EXIT=137 bash scripts/run_steps.sh "$SD/5_7d_fastcar.txt" "$LD/5_7d_fastcar"
bash scripts/run_steps.sh "$SD/6_de.txt"          "$LD/6_de"

secs=$(( $(date +%s) - start ))
{
  echo "Mismatch seed 1 reproduced in ${secs} s ($(( secs / 3600 )) h $(( secs % 3600 / 60 )) min)."
  echo "Scores: results/04b_de/mm_anchor/seed1/ and results/04b_de/mm_truth/seed1/"
  echo "Check:  md5sum -c reference/mm_seed1/md5.txt"
  echo "Step logs: $LD/"
} | tee "$OUT/done.txt"
