#!/usr/bin/env bash
# Run a list of R steps, one container per step, each under the 10 GiB cap
# with the memory poller; stop at the first step that exits non-zero.
#
# Usage (from anywhere; runs from the project root):
#   bash scripts/run_steps.sh <steps-file> <log-dir>
#
# <steps-file>: one step per line, "<tag> <script> KEY=VAL KEY=VAL ...";
# blank lines and lines starting with # are skipped. Example:
#   gen_planted_16 analysis/04_sim_generate.R SEED=1 LAYER=planted SAMPLE=16
#   chk_summary analysis/checks/04k_sim_checks.R SEED=1 SAMPLE=summary
#
# Per step: `docker run --rm --memory=10g --memory-swap=10g` with the host
# UID/GID, EXPERIMENT_HUB_CACHE set and the KEY=VAL pairs as -e variables;
# scripts/poll_container_memory.sh logs memory to <log-dir>/mem_<tag>.log
# and R's output goes to <log-dir>/<tag>.log. One line per step is appended
# to <log-dir>/steps_summary.txt: exit code, peak anon (R's own memory,
# column 4 of the poller log; column 5 is file cache) and seconds.
#
# Image: $IMAGE if set, else ambient-r:0.5 (the current image).
# Container name: $RUN_NAME if set, else ambient-run.
#
# Stops only on a non-zero exit. Checks that record pass = FALSE in a CSV
# without failing (e.g. 04k per-sample rows) must be read separately.
#
# Added 2026-10-11 (Phase 4b step 3; both opt-in, defaults unchanged):
#   ALLOW_EXIT=137   a step killed at the memory cap (exit 137) is logged as
#                    "MEMCAP" (tool failure, memory cap 10 GiB) and the list
#                    continues; any other non-zero exit still stops.
#   DONE_FILE=<path> (in a step's KEY=VAL list) resume: the step is skipped
#                    only if that file exists (a final output written with
#                    save_atomic(), never a log).

set -u
STEPS="$(realpath "$1")"
LOGD="$2"
cd "$(dirname "$0")/.."
[[ -f .project-root ]] || { echo "Not the project root: $PWD"; exit 2; }
mkdir -p "$LOGD"
SUM="$LOGD/steps_summary.txt"
NAME="${RUN_NAME:-ambient-run}"   # RUN_NAME lets two step lists run side by side
IMAGE="${IMAGE:-ambient-r:0.5}"

while read -r tag script envs; do
  [[ -z "$tag" || "$tag" == \#* ]] && continue
  done_file=""
  for e in $envs; do [[ "$e" == DONE_FILE=* ]] && done_file="${e#DONE_FILE=}"; done
  if [[ -n "$done_file" && -f "$done_file" ]]; then
    echo "$tag skipped (output exists: $done_file)" | tee -a "$SUM"
    continue
  fi
  eargs=()
  for e in $envs; do eargs+=(-e "$e"); done
  bash scripts/poll_container_memory.sh "$NAME" "$LOGD/mem_$tag.log" &
  poller=$!
  start=$(date +%s)
  docker run --rm --name "$NAME" --memory=10g --memory-swap=10g \
    --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache "${eargs[@]}" \
    -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
    "$IMAGE" Rscript "$script" > "$LOGD/$tag.log" 2>&1 < /dev/null
  rc=$?
  wait "$poller" 2>/dev/null
  peak=$(awk 'NR > 1 && $4 ~ /^[0-9]+$/ { a = $4 / 2^30; if (a > m) m = a } END { printf "%.2f", m }' "$LOGD/mem_$tag.log")
  echo "$tag exit=$rc peak_anon_GiB=$peak secs=$(( $(date +%s) - start ))" | tee -a "$SUM"
  if [[ $rc -eq 137 && "${ALLOW_EXIT:-}" == "137" ]]; then
    echo "$tag MEMCAP (exit 137: tool failure, memory cap 10 GiB; continuing)" | tee -a "$SUM"
    continue
  fi
  if [[ $rc -ne 0 ]]; then
    echo "STOPPED at $tag (exit $rc)" | tee -a "$SUM"
    tail -20 "$LOGD/$tag.log"
    exit "$rc"
  fi
done < "$STEPS"
echo "ALL STEPS DONE" | tee -a "$SUM"
