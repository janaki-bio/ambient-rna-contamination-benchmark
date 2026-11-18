#!/usr/bin/env bash
# Phase 4b step 7 (docs/phase4b_design.md C): write the composition-mismatch
# step lists for scripts/run_steps.sh (2026-10-15).
#   7a_generate.txt  analysis/04_sim_generate.R, LAYER=<mm scenario>, group B
#                    samples of each seed (168 units)
#   7b_checks.txt    analysis/checks/04zb_mm_checks.R: qref, the 168 mm
#                    units, one regeneration per scenario, summary (exits 1
#                    on any failure, so the run stops)
#   7c_methods.txt   analysis/04_methods_sample.R (7 atlas methods), no
#                    STOP_ON_FAIL: tool failures (tool errors, empty soup
#                    ranges) are recorded in the unit's CSV with their
#                    messages and the list continues (frozen 4b failure
#                    rule); unexpected script errors, missing inputs and
#                    guard violations still exit non-zero and stop
#   7d_fastcar.txt   analysis/04b_fastcar_sample.R, PRIMARY (all units),
#                    then SECONDARY, then RECOMMENDED; one variant per process
# Units: the 6 mm scenarios x group B samples of seeds 1-5 (group A reuses
# its f0 results; groups "B"). Group membership is read from each seed's
# plan; both anchor files must exist for every group B sample. Every step
# carries DONE_FILE = its final CSV (written last, atomically), so a rerun of
# a list skips only finished units. Also writes
# results/checks/04zb_mm_checks/reproduce_list.txt (read by the 04zb summary).
# Usage (project root): bash scripts/make_mm_steps.sh

set -euo pipefail
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root"; exit 2; }
OUT=results/04b_mm/steps
CHK=results/checks/04zb_mm_checks
mkdir -p "$OUT" "$CHK"
SCEN=(mm_w0.00_c6_f0.10 mm_w0.25_c6_f0.10 mm_w0.75_c6_f0.10 mm_w1.00_c6_f0.10 mm_w0.25_c6_f0.05 mm_w0.75_c6_f0.05)
K=analysis/checks/04zb_mm_checks.R

declare -A GB
while read -r seed b; do GB[$seed]="$b"; done < <(docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$PWD":/home/rstudio/project -w /home/rstudio/project "${IMAGE:-ambient-r:0.5}" \
  Rscript -e "source('analysis/sim_helpers.R'); for (k in 1:5) cat(k, paste(readRDS(plan_file(k))\$group_B, collapse = ' '), '\n')")
for seed in 1 2 3 4 5; do
  [[ -n "${GB[$seed]:-}" ]] || { echo "No group B for seed $seed"; exit 1; }
  for s in ${GB[$seed]}; do for a in c6_f0.10 c6_f0.05; do
    f=data/intermediate/04_sim/seed$seed/$a/sample$s.rds
    [[ -f "$f" ]] || { echo "Missing anchor file $f"; exit 1; }
  done; done
done

units() {   # -> "seed scenario sample" lines
  for seed in 1 2 3 4 5; do for sc in "${SCEN[@]}"; do for s in ${GB[$seed]}; do echo "$seed $sc $s"; done; done; done
}

{
  echo "# Phase 4b step 7a: generate the composition-mismatch scenario files (group B)"
  units | while read -r seed sc s; do
    echo "gen_s${seed}_${sc}_$s analysis/04_sim_generate.R SEED=$seed LAYER=$sc SAMPLE=$s DONE_FILE=results/04_sim/seed$seed/$sc/sample$s.csv"
  done
} > "$OUT/7a_generate.txt"

: > "$CHK/reproduce_list.txt.new"
{
  echo "# Phase 4b step 7b: 04zb checks (stop on any failure)"
  echo "mmchk_qref $K LAYER=qref"
  units | while read -r seed sc s; do
    echo "mmchk_s${seed}_${sc}_$s $K LAYER=mm SEED=$seed SCENARIO=$sc SAMPLE=$s"
  done
  # One regeneration per scenario: scenario i on seed ((i - 1) mod 5) + 1, its
  # i-th group B sample (cycling), so seeds and samples vary.
  for i in "${!SCEN[@]}"; do
    seed=$(( i % 5 + 1 )); read -ra g <<< "${GB[$seed]}"; s=${g[$(( i % ${#g[@]} ))]}; sc=${SCEN[$i]}
    echo "mmchk_repro_s${seed}_${sc}_$s $K LAYER=reproduce REPRO_LAYER=$sc SEED=$seed SAMPLE=$s"
    echo "reproduce_${sc}_seed${seed}_sample$s.csv" >> "$CHK/reproduce_list.txt.new"
  done
  echo "mmchk_summary $K LAYER=summary"
} > "$OUT/7b_checks.txt"
mv "$CHK/reproduce_list.txt.new" "$CHK/reproduce_list.txt"

{
  echo "# Phase 4b step 7c: 7 atlas methods on the mismatch data (group B; tool failures recorded, list continues)"
  units | while read -r seed sc s; do
    echo "meth_s${seed}_${sc}_$s analysis/04_methods_sample.R SEED=$seed SCENARIO=$sc SAMPLE=$s DONE_FILE=results/04_methods/seed$seed/$sc/sample$s.csv"
  done
} > "$OUT/7c_methods.txt"

{
  echo "# Phase 4b step 7d: FastCAR on the mismatch data, PRIMARY then SECONDARY then RECOMMENDED"
  for v in primary secondary recommended; do
    units | while read -r seed sc s; do
      echo "fc_${v}_s${seed}_${sc}_$s analysis/04b_fastcar_sample.R SEED=$seed SCENARIO=$sc SAMPLE=$s VARIANT=$v DONE_FILE=results/04b_fastcar/$v/seed$seed/$sc/sample$s.csv"
    done
  done
} > "$OUT/7d_fastcar.txt"

for f in 7a_generate 7b_checks 7c_methods 7d_fastcar; do
  printf "%-12s %4d steps\n" "$f" "$(grep -vc '^#' "$OUT/$f.txt")"
done
