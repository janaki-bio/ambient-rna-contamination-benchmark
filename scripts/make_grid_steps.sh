#!/usr/bin/env bash
# Write the full-grid step list for one seed (docs/phase4_design.md,
# section 9, step 5) for scripts/run_steps.sh:
#   1. generate the 7 contaminated scenarios for the seed's group B samples
#      (planted layer must exist);
#   2. 04k: f0 and the 7 scenarios for all 11 samples, one reproduce check
#      (c6_f0.10, first group B sample), loader guard (first group B and
#      first group A sample), then the summary (exits 1 on any failure, so
#      the run stops before the methods);
#   3. methods (04_methods_sample.R): f0 for all 11 samples, then each
#      scenario for group B only; group A at f > 0 reuses f0 (section 9).
# Group membership is read from the seed's plan.
# STOP_ON_FAIL_SCEN (optional, comma-separated scenarios): their method steps
# get STOP_ON_FAIL=1, so any method failure there stops the run (use where
# no failure is expected, e.g. c1_f0.10 when sample 28 is in group A).
# Usage: [STOP_ON_FAIL_SCEN=c1_f0.10] bash scripts/make_grid_steps.sh <seed> > <steps-file>

set -euo pipefail
SEED="$1"
cd "$(dirname "$0")/.."
read -r B A < <(docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$PWD":/home/rstudio/project -w /home/rstudio/project "${IMAGE:-ambient-r:0.5}" \
  Rscript -e "source('analysis/sim_helpers.R'); p <- readRDS(plan_file($SEED)); cat(paste(p\$group_B, collapse = ','), paste(p\$group_A, collapse = ','), '\n')")
IFS=, read -ra GB <<< "$B"
IFS=, read -ra GA <<< "$A"
ALL=(16 33 34 35 24 25 28 17 29 36 37)
SCEN=(c1_f0.02 c1_f0.05 c1_f0.10 c6_f0.02 c6_f0.05 c6_f0.10 c6_f0.20)
K=analysis/checks/04k_sim_checks.R

echo "# Seed $SEED full grid. Group B: $B; group A: $A"
for sc in "${SCEN[@]}"; do for s in "${GB[@]}"; do
  echo "gen_s${SEED}_${sc}_$s analysis/04_sim_generate.R SEED=$SEED LAYER=$sc SAMPLE=$s"; done; done
for ly in f0 "${SCEN[@]}"; do for s in "${ALL[@]}"; do
  echo "chk_s${SEED}_${ly}_$s $K SEED=$SEED LAYER=$ly SAMPLE=$s"; done; done
echo "chk_s${SEED}_repro_c6_f0.10_${GB[0]} $K SEED=$SEED LAYER=reproduce REPRO_LAYER=c6_f0.10 SAMPLE=${GB[0]}"
echo "chk_s${SEED}_guard_${GB[0]} $K SEED=$SEED LAYER=loader_guard SAMPLE=${GB[0]}"
echo "chk_s${SEED}_guard_${GA[0]} $K SEED=$SEED LAYER=loader_guard SAMPLE=${GA[0]}"
echo "chk_s${SEED}_summary $K SEED=$SEED SAMPLE=summary"
for s in "${ALL[@]}"; do
  echo "meth_s${SEED}_f0_$s analysis/04_methods_sample.R SEED=$SEED SCENARIO=f0 SAMPLE=$s"; done
for sc in "${SCEN[@]}"; do for s in "${GB[@]}"; do
  sof=""; [[ ",${STOP_ON_FAIL_SCEN:-}," == *",$sc,"* ]] && sof=" STOP_ON_FAIL=1"
  echo "meth_s${SEED}_${sc}_$s analysis/04_methods_sample.R SEED=$SEED SCENARIO=$sc SAMPLE=$s$sof"; done; done
