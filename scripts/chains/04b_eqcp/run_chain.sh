#!/usr/bin/env bash
cd "$(dirname "$0")/../.."
for f in cp_a_generate cp_b_checks cp_c_methods cp_d_fastcar cp_e_null; do
  echo "=== $f $(date -u +%FT%TZ)"
  bash scripts/run_steps.sh results/04b_eqcp/steps/$f.txt results/04b_eqcp/logs/$f || { echo "CHAIN STOPPED at $f"; exit 1; }
done
echo "CHAIN DONE $(date -u +%FT%TZ)"
