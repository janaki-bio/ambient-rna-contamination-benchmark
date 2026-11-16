#!/usr/bin/env bash
cd "$(dirname "$0")/../.."
for f in e_refit e_analyse; do
  echo "=== $f $(date -u +%FT%TZ)"
  bash scripts/run_steps.sh results/04b_matched/steps/$f.txt results/04b_matched/logs/$f || { echo "CHAIN STOPPED at $f"; exit 1; }
done
echo "CHAIN DONE $(date -u +%FT%TZ)"
