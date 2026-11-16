#!/usr/bin/env bash
# Write the step list for sensitivity set 3, SoupX soup ranges
# (docs/phase4_design.md section 4; Step 4.6, 2026-10-06) for
# scripts/run_steps.sh:
#   1. per seed: analysis/04_soupx_range_sample.R for f0 x all 11 samples
#      (VARIANTS=peak,low10), then each scenario for group B only (c = 6:
#      peak,low10; c = 1: peak). Group A at f > 0 reuses its f0 result.
#      The script itself skips low10 where check 04r found the range empty
#      in a group B sample (failure record, no SoupX run).
#      Peak-window steps get STOP_ON_FAIL=1 (no failure is expected: the
#      window is the true empty-droplet peak in every sample).
#   2. DE per seed for each variant (analysis/04_methods_de.R with
#      SOUPX_IN_DIR; all seven methods, the non-SoupX ones from the primary
#      per-sample results); low10 on f0 and the c = 6 scenarios only.
#   3. 04_grid_summary.R and 04_sens_compare.R per variant.
# Usage: bash scripts/make_soupx_range_steps.sh [seeds, default "1 2 3 4 5"] > <steps-file>

set -euo pipefail
SEEDS="${1:-1 2 3 4 5}"
cd "$(dirname "$0")/.."
ALL=(16 33 34 35 24 25 28 17 29 36 37)
SCEN=(c1_f0.02 c1_f0.05 c1_f0.10 c6_f0.02 c6_f0.05 c6_f0.10 c6_f0.20)
ALLSC=f0,c1_f0.02,c1_f0.05,c1_f0.10,c6_f0.02,c6_f0.05,c6_f0.10,c6_f0.20
C6SC=f0,c6_f0.02,c6_f0.05,c6_f0.10,c6_f0.20
R=analysis/04_soupx_range_sample.R

echo "# Sensitivity set 3 (SoupX soup ranges), seeds: $SEEDS"
for SEED in $SEEDS; do
  B=$(docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$PWD":/home/rstudio/project -w /home/rstudio/project "${IMAGE:-ambient-r:0.4}" \
    Rscript -e "source('analysis/sim_helpers.R'); cat(paste(readRDS(plan_file($SEED))\$group_B, collapse = ','))")
  IFS=, read -ra GB <<< "$B"
  echo "# Seed $SEED, group B: $B"
  for s in "${ALL[@]}"; do
    echo "sxr_s${SEED}_f0_$s $R SEED=$SEED SCENARIO=f0 SAMPLE=$s VARIANTS=peak,low10 STOP_ON_FAIL=1"; done
  for sc in "${SCEN[@]}"; do
    v=peak; [[ $sc == c6_* ]] && v=peak,low10
    for s in "${GB[@]}"; do
      echo "sxr_s${SEED}_${sc}_$s $R SEED=$SEED SCENARIO=$sc SAMPLE=$s VARIANTS=$v STOP_ON_FAIL=1"; done; done
done
for SEED in $SEEDS; do
  echo "de_soupx_peak_s$SEED analysis/04_methods_de.R SEED=$SEED SET=soupx_peak SOUPX_IN_DIR=data/intermediate/04_sens/soupx_peak SCENARIOS=$ALLSC"
  echo "de_soupx_low10_s$SEED analysis/04_methods_de.R SEED=$SEED SET=soupx_low10 SOUPX_IN_DIR=data/intermediate/04_sens/soupx_low10 SCENARIOS=$C6SC"
done
if [[ "$SEEDS" == "1 2 3 4 5" ]]; then
  echo "sum_soupx_peak analysis/04_grid_summary.R SET=soupx_peak CC_DIR=results/04_sens/soupx_peak/per_sample"
  echo "cmp_soupx_peak analysis/04_sens_compare.R SET=soupx_peak"
  echo "sum_soupx_low10 analysis/04_grid_summary.R SET=soupx_low10 SCENARIOS=$C6SC CC_DIR=results/04_sens/soupx_low10/per_sample"
  echo "cmp_soupx_low10 analysis/04_sens_compare.R SET=soupx_low10"
fi
