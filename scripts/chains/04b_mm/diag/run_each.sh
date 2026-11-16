#!/usr/bin/env bash
# Run each line of a step list as its own scripts/run_steps.sh call, so a
# failing step is logged and the next one still runs (7b remaining checks).
set -u
LIST="$1"; LOGD="$2"; TMPD="$LOGD/one_step_lists"; mkdir -p "$TMPD"
while read -r line; do
  [[ -z "$line" || "$line" == \#* ]] && continue
  tag="${line%% *}"; echo "$line" > "$TMPD/$tag.txt"
  bash scripts/run_steps.sh "$TMPD/$tag.txt" "$LOGD"
done < "$LIST"
echo "RUN_EACH FINISHED" | tee -a "$LOGD/steps_summary.txt"
