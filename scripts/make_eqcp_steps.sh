#!/usr/bin/env bash
# Phase 4b step 8, common-profile control (docs/phase4b_design.md B; E1
# failed, docs/decision_log.md, 2026-10-16 decision 4 and 2026-10-17): write the step
# lists for scripts/run_steps.sh. Null version only, 11 units, SEED=0.
#   cp0_regression.txt  before any control data: existing generator branches
#                       regenerated into results/04b_eqcp/regression/regen
#                       (OUT_FILE; md5 compared on the host); 04y guards
#                       seeds 1-2 (TAG=cp); 04z default mode into a scratch
#                       OUT_DIR (qref, added 28, eq_null 24; CSVs compared
#                       with the stored rows except seconds); eq_null null
#                       DE into a scratch RES_DIR (compared with the stored
#                       results/04b_null/eq_null_c6_f0.05 CSVs)
#   cp_a_generate.txt   eqcp_added x 11, then eqcp_null_c6_f0.05 x 11
#   cp_b_checks.txt     04z PROFILE=common: qref, added x 11, eq_null x 11,
#                       reproduce (added 28, null 24), summary
#   cp_c_methods.txt    04_methods_sample.R x 11, STOP_ON_FAIL=1
#   cp_d_fastcar.txt    04b_fastcar_sample.R PRIMARY, SECONDARY, RECOMMENDED
#                       x 11
#   cp_e_null.txt       04b_null_de.R SCENARIO=eqcp_null_c6_f0.05, then
#                       04b_e1_control.R
# Every step except the regression and checks carries DONE_FILE.
# Usage (project root): bash scripts/make_eqcp_steps.sh

set -eu
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root"; exit 2; }
OUT=results/04b_eqcp/steps
REG=results/04b_eqcp/regression
mkdir -p "$OUT" "$REG/regen" results/checks/04z_eqcp_checks
SAMPLES="16 33 34 35 24 25 28 17 29 36 37"
SC=eqcp_null_c6_f0.05

{
  echo "# Common-profile control, regression before any control data (code under review)"
  echo "regen_planted_s1_16 analysis/04_sim_generate.R SEED=1 LAYER=planted SAMPLE=16 OUT_FILE=$REG/regen/planted_s1_16.rds"
  echo "regen_c6_f0.10_s1_33 analysis/04_sim_generate.R SEED=1 LAYER=c6_f0.10 SAMPLE=33 OUT_FILE=$REG/regen/c6_f0.10_s1_33.rds"
  echo "regen_eq_added_28 analysis/04_sim_generate.R LAYER=eq_added SAMPLE=28 OUT_FILE=$REG/regen/eq_added_28.rds"
  echo "regen_eq_s3_24 analysis/04_sim_generate.R SEED=3 LAYER=eq_c6_f0.05 SAMPLE=24 OUT_FILE=$REG/regen/eq_c6_f0.05_s3_24.rds"
  echo "regen_eq_null_28 analysis/04_sim_generate.R LAYER=eq_null_c6_f0.05 SAMPLE=28 OUT_FILE=$REG/regen/eq_null_28.rds"
  echo "regen_mm_s4_24 analysis/04_sim_generate.R SEED=4 LAYER=mm_w0.25_c6_f0.10 SAMPLE=24 OUT_FILE=$REG/regen/mm_w0.25_c6_f0.10_s4_24.rds"
  echo "guards_s1 analysis/checks/04y_refactor_regression.R MODE=guards SEED=1 TAG=cp"
  echo "guards_s2 analysis/checks/04y_refactor_regression.R MODE=guards SEED=2 TAG=cp"
  echo "z_qref analysis/checks/04z_eq_checks.R LAYER=qref OUT_DIR=$REG/04z_default"
  echo "z_added_28 analysis/checks/04z_eq_checks.R LAYER=added SAMPLE=28 OUT_DIR=$REG/04z_default"
  echo "z_null_24 analysis/checks/04z_eq_checks.R LAYER=eq_null SAMPLE=24 OUT_DIR=$REG/04z_default"
  echo "null_eq_rerun analysis/04b_null_de.R SCENARIO=eq_null_c6_f0.05 RES_DIR=$REG/null_eq"
} > "$OUT/cp0_regression.txt"

{
  echo "# Common-profile control 8.cp.a: generation (11 added layers, 11 null files)"
  for s in $SAMPLES; do
    echo "cpgen_added_$s analysis/04_sim_generate.R LAYER=eqcp_added SAMPLE=$s DONE_FILE=results/04_sim/eqcp_c6_f0.05/added_sample$s.csv"
  done
  for s in $SAMPLES; do
    echo "cpgen_null_$s analysis/04_sim_generate.R LAYER=$SC SAMPLE=$s DONE_FILE=results/04_sim/null/$SC/sample$s.csv"
  done
} > "$OUT/cp_a_generate.txt"

printf "reproduce_eqcp_added_sample28.csv\nreproduce_%s_sample24.csv\n" "$SC" > results/checks/04z_eqcp_checks/reproduce_list.txt
{
  echo "# Common-profile control 8.cp.b: 04z PROFILE=common (stop on any failure)"
  echo "cpchk_qref analysis/checks/04z_eq_checks.R PROFILE=common LAYER=qref"
  for s in $SAMPLES; do echo "cpchk_added_$s analysis/checks/04z_eq_checks.R PROFILE=common LAYER=added SAMPLE=$s"; done
  for s in $SAMPLES; do echo "cpchk_null_$s analysis/checks/04z_eq_checks.R PROFILE=common LAYER=eq_null SAMPLE=$s"; done
  echo "cpchk_repro_added_28 analysis/checks/04z_eq_checks.R PROFILE=common LAYER=reproduce REPRO_LAYER=eqcp_added SAMPLE=28"
  echo "cpchk_repro_null_24 analysis/checks/04z_eq_checks.R PROFILE=common LAYER=reproduce REPRO_LAYER=$SC SAMPLE=24"
  echo "cpchk_summary analysis/checks/04z_eq_checks.R PROFILE=common LAYER=summary"
} > "$OUT/cp_b_checks.txt"

{
  echo "# Common-profile control 8.cp.c: 7 atlas methods (11 units, SEED=0)"
  for s in $SAMPLES; do
    echo "cpmeth_$s analysis/04_methods_sample.R SEED=0 SCENARIO=$SC SAMPLE=$s STOP_ON_FAIL=1 DONE_FILE=results/04_methods/seed0/$SC/sample$s.csv"
  done
} > "$OUT/cp_c_methods.txt"

{
  echo "# Common-profile control 8.cp.d: FastCAR PRIMARY, SECONDARY, RECOMMENDED (3 x 11 units)"
  for v in primary secondary recommended; do
    for s in $SAMPLES; do
      echo "cpfc_${v}_$s analysis/04b_fastcar_sample.R SEED=0 SCENARIO=$SC SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed0/$SC/sample$s.csv"
    done
  done
} > "$OUT/cp_d_fastcar.txt"

{
  echo "# Common-profile control 8.cp.e: null DE (40 runs per method) and the E1 table"
  echo "cpnull analysis/04b_null_de.R SCENARIO=$SC DONE_FILE=results/04b_null/$SC/summary.txt"
  echo "cpe1 analysis/04b_e1_control.R"
} > "$OUT/cp_e_null.txt"

for f in cp0_regression cp_a_generate cp_b_checks cp_c_methods cp_d_fastcar cp_e_null; do
  printf "%-15s %4d steps\n" "$f" "$(grep -vc '^#' "$OUT/$f.txt")"
done
