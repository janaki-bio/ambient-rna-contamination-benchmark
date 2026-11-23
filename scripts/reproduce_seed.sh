#!/usr/bin/env bash
# Reproduce one seed of the Phase 4 primary grid end to end, with the
# existing scripts and scripts/run_steps.sh (one container per step, 10 GiB
# cap, memory poller, stop on the first failure):
#
#   1. base data (seed-independent; skipped where already present):
#      a. 04j, per sample: download the atlas raw / processed files into
#         data/cache (ExperimentHub) and check raw cell columns = processed
#         counts; then the 04j summary (exits 1 on any mismatch);
#      b. 04e, per atlas sample: empty-droplet window, t and median library
#         (read by 04_sim_prepare.R, the 04k checks and 04_methods_de.R);
#         the 04e summary is not run (it also needs Tal1 and Phase 3); if
#         an e04 step fails, its atlas_sample<N>.csv is deleted before exit;
#      c. check 04c's balanced splits: the tracked copy
#         analysis/checks/04c_splits_primary.csv is placed at
#         results/checks/04c_design_rank/splits_primary.csv if that file is
#         absent (04c itself needs 04a, which downloads Tal1 and other
#         datasets not used here);
#      d. 04_sim_prepare.R: base data per sample, then SAMPLE=shared. The
#         script stops here if a 04e or 04c reference file is missing, as
#         04_sim_prepare.R would otherwise skip those comparisons;
#   2. plan for this seed (04_sim_plan.R, SEEDS=<seed>), then check 04p
#      (method-file lookup: group membership from the plan; stand-in files
#      only, no real data);
#   3. planted layer for all 11 samples (04_sim_generate.R LAYER=planted),
#      then its 04k checks (LAYER=planted, all 11 samples, and one
#      reproduce-planted check on the sample the original run used); these
#      are not in make_grid_steps.sh, and the 04k summary in step 4 reports
#      them;
#   4. scripts/make_grid_steps.sh <seed>: the 7 contaminated scenarios for
#      the seed's group B samples, the 04k simulation checks and their
#      summary (exits 1 on any failure that is not a listed known
#      exception), then all seven methods per sample (04_methods_sample.R);
#   5. check 04l (one-pass soup profiles equal the stock computations;
#      f0 sample 37 and c6_f0.10 on the seed's first group B sample, as
#      run on seed 1 originally), 04q completeness check, then DE, scoring
#      and the seed summary (04_methods_de.R, all 8 scenarios);
#   6. scripts/verify_base_checks.R: repeats the 04e and 04c comparisons on
#      the finished base data and fails if either reference is missing or
#      differs (04_sim_prepare.R prints nothing when they pass).
#
# The cross-seed tables and figures (analysis/04_grid_summary.R) need all
# five seeds: run this script for seeds 1-5, then that script.
#
# Usage (from anywhere; runs from the project root):
#   bash scripts/reproduce_seed.sh <seed 1-5>
# Long runs: launch detached, e.g.
#   setsid nohup bash scripts/reproduce_seed.sh 1 > reproduce_seed1.out 2>&1 &
# Re-running after an interruption resumes: steps whose final output exists
# are skipped (DONE_FILE in run_steps.sh). The 04k checks always rerun.
#
# Image: $IMAGE if set, else ambient-r:0.5 (build it first; see docs/REPRODUCE.md).
# Outputs: data/intermediate/ and results/ as for the original runs; the
# step lists and per-step logs (exit code, peak memory, seconds) go to
# results/reproduce/seed<seed>/.

set -euo pipefail
SEED="${1:-}"
[[ "$SEED" =~ ^[1-5]$ ]] || { echo "Usage: bash scripts/reproduce_seed.sh <seed 1-5>"; exit 2; }
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root: $PWD"; exit 2; }
export IMAGE="${IMAGE:-ambient-r:0.5}"
docker image inspect "$IMAGE" > /dev/null 2>&1 || { echo "Docker image $IMAGE not found (build it first; see docs/REPRODUCE.md)"; exit 2; }

OUT="results/reproduce/seed$SEED"
LOGD="$OUT/logs"
mkdir -p "$OUT" "$LOGD"
SAMPLES=(16 33 34 35 24 25 28 17 29 36 37)
SCEN_ALL="f0,c1_f0.02,c1_f0.05,c1_f0.10,c6_f0.02,c6_f0.05,c6_f0.10,c6_f0.20"
BASE=data/intermediate/04_base
SIMD=data/intermediate/04_sim/seed$SEED
METD=data/intermediate/04_methods/seed$SEED
start=$(date +%s)

# ---- 1a-b: downloads, 04j, 04e ----------------------------------------------
S0="$OUT/steps_0_download_04j_04e.txt"
E04=results/checks/04e_empty_droplet_rho
{
  echo "# Seed $SEED: downloads with check 04j, then check 04e (atlas samples)"
  for s in "${SAMPLES[@]}"; do
    echo "dl_04j_$s analysis/checks/04j_raw_vs_processed_check.R SAMPLE=$s DONE_FILE=results/checks/04j_raw_vs_processed/sample$s.csv"; done
  echo "dl_04j_summary analysis/checks/04j_raw_vs_processed_check.R SAMPLE=summary"
  for s in "${SAMPLES[@]}"; do
    echo "e04_$s analysis/checks/04e_empty_droplet_rho_check.R SAMPLE=atlas:$s DONE_FILE=$E04/atlas_sample$s.csv"; done
} > "$S0"
rc=0
bash scripts/run_steps.sh "$S0" "$LOGD" || rc=$?
if (( rc )); then
  # A failed 04e step may have left a partial atlas_sample<N>.csv (written
  # without an atomic rename); delete it so a rerun cannot treat it as done.
  failed=$(tail -1 "$LOGD/steps_summary.txt" | sed -n 's/^STOPPED at e04_\([0-9]*\) .*/\1/p')
  if [[ -n "$failed" && -f "$E04/atlas_sample$failed.csv" ]]; then
    rm -f "$E04/atlas_sample$failed.csv"
    echo "Deleted $E04/atlas_sample$failed.csv (step e04_$failed failed)"
  fi
  exit "$rc"
fi

# ---- 1c: 04c splits reference; guard before the base data ---------------------
C04=results/checks/04c_design_rank/splits_primary.csv
if [[ ! -f "$C04" ]]; then
  install -D -m 644 analysis/checks/04c_splits_primary.csv "$C04"
  echo "Placed $C04 from analysis/checks/04c_splits_primary.csv"
fi
missing=()
for s in "${SAMPLES[@]}"; do [[ -f "$E04/atlas_sample$s.csv" ]] || missing+=("$E04/atlas_sample$s.csv"); done
[[ -f "$C04" ]] || missing+=("$C04")
if (( ${#missing[@]} )); then
  echo "STOPPED: reference file(s) missing, 04_sim_prepare.R would skip its checks: ${missing[*]}"
  exit 1
fi

# ---- 1d-3: base data, plan, planted layer + checks ----------------------------
S1="$OUT/steps_1_base_plan_planted.txt"
{
  echo "# Seed $SEED: base data, plan, planted layer and its 04k checks"
  for s in "${SAMPLES[@]}"; do
    echo "base_$s analysis/04_sim_prepare.R SAMPLE=$s DONE_FILE=$BASE/sample${s}_vectors.rds"; done
  echo "base_shared analysis/04_sim_prepare.R SAMPLE=shared DONE_FILE=results/04_sim/base/samples.csv"
  echo "plan_s$SEED analysis/04_sim_plan.R SEEDS=$SEED DONE_FILE=results/04_sim/seed$SEED/class_sizes.csv"
  echo "chk04p_s$SEED analysis/checks/04p_method_file_guard_check.R SEED=$SEED"
  for s in "${SAMPLES[@]}"; do
    echo "gen_s${SEED}_planted_$s analysis/04_sim_generate.R SEED=$SEED LAYER=planted SAMPLE=$s DONE_FILE=$SIMD/planted/sample$s.rds"; done
  # 04k checks of the planted layer (always rerun). Reproduce-planted
  # sample per seed as in the original runs: 16, 33, 28, 37, 24.
  RP=(16 33 28 37 24)
  for s in "${SAMPLES[@]}"; do
    echo "chk_s${SEED}_planted_$s analysis/checks/04k_sim_checks.R SEED=$SEED LAYER=planted SAMPLE=$s"; done
  echo "chk_s${SEED}_repro_planted_${RP[SEED-1]} analysis/checks/04k_sim_checks.R SEED=$SEED LAYER=reproduce REPRO_LAYER=planted SAMPLE=${RP[SEED-1]}"
} > "$S1"
bash scripts/run_steps.sh "$S1" "$LOGD"

# ---- 4: scenarios, 04k checks, methods (make_grid_steps.sh) ------------------
# Resume markers added to the generated list: a scenario file or a method
# result that exists is not recomputed.
S2="$OUT/steps_2_grid.txt"
bash scripts/make_grid_steps.sh "$SEED" | awk -v simd="$SIMD" -v metd="$METD" '
  $1 ~ /^gen_/  { for (i = 3; i <= NF; i++) { split($i, kv, "="); v[kv[1]] = kv[2] }
                  print $0 " DONE_FILE=" simd "/" v["LAYER"] "/sample" v["SAMPLE"] ".rds"; next }
  $1 ~ /^meth_/ { for (i = 3; i <= NF; i++) { split($i, kv, "="); v[kv[1]] = kv[2] }
                  print $0 " DONE_FILE=" metd "/" v["SCENARIO"] "/sample" v["SAMPLE"] ".rds"; next }
  { print }' > "$S2"
bash scripts/run_steps.sh "$S2" "$LOGD"

# ---- 5: completeness, DE, scoring, seed summary -----------------------------
S3="$OUT/steps_3_de.txt"
# First group B sample of the seed, as used by the grid's reproduce check.
GB0=$(sed -n 's/.*LAYER=reproduce REPRO_LAYER=c6_f0.10 SAMPLE=\([0-9]*\).*/\1/p' "$S2")
[[ -n "$GB0" ]] || { echo "STOPPED: no group B sample found in $S2"; exit 1; }
{
  echo "# Seed $SEED: 04l, DE and scoring"
  echo "chk04l_s${SEED}_f0_37 analysis/checks/04l_method_helpers_check.R SEED=$SEED SCENARIO=f0 SAMPLE=37"
  echo "chk04l_s${SEED}_c6_f0.10_$GB0 analysis/checks/04l_method_helpers_check.R SEED=$SEED SCENARIO=c6_f0.10 SAMPLE=$GB0"
  echo "preflight_04q_s$SEED analysis/checks/04q_method_results_complete.R SEEDS=$SEED"
  echo "de_s$SEED analysis/04_methods_de.R SEED=$SEED SCENARIOS=$SCEN_ALL"
  echo "verify_base_checks scripts/verify_base_checks.R"
} > "$S3"
bash scripts/run_steps.sh "$S3" "$LOGD"

secs=$(( $(date +%s) - start ))
peak=$(awk '{ for (i = 1; i <= NF; i++) if ($i ~ /^peak_anon_GiB=/) { split($i, a, "="); if (a[2] + 0 > m) m = a[2] + 0 } } END { printf "%.2f", m }' "$LOGD/steps_summary.txt")
{
  echo "Seed $SEED reproduced in ${secs} s ($(( secs / 3600 )) h $(( secs % 3600 / 60 )) min); peak R memory of any step ${peak} GiB."
  echo "Seed summary: results/04_methods/seed$SEED/summary.txt"
  echo "Simulation checks: results/checks/04k_sim_checks/seed$SEED/"
  echo "Step log: $LOGD/steps_summary.txt"
} | tee "$OUT/done.txt"
