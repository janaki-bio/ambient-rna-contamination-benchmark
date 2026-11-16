#!/usr/bin/env bash
# Phase 4b step 8.0 regression comparison: the default 04_methods_de.R
# outputs for seeds 1-5 (results/04b_de/regression/seed<k>, written with
# RES_DIR) must be byte-identical to the stored Phase 4 DE outputs
# (results/04_methods/seed<k>): every CSV with cmp; summary.txt with diff
# after masking only the timestamp line (line 1) and the run-time line
# ("<n> s") on both sides.
# Set line (author rule, 2026-10-16, tightened the same day): the regression
# summary must contain exactly one line equal to the full expected Set
# line SET_LINE (exact string) and the stored summary no line starting
# "Set: "; that one line is dropped on the regression side, everything else
# compared as above. SET_LINE is the line the Step 4.6 regression (pre-8.0
# code, results/04_sens/regress_default/seed1) printed, with its set name
# regress_default replaced by primary (04_methods_de.R's default name).
# Reason: 04_methods_de.R prints the line since Step 4.6 (d1d1081,
# 2026-10-06), after the stored Phase 4 summaries were written
# (2026-10-05). Any other difference fails.
# The null_f0 "none" regression is checked inside 04b_null_de.R
# (identical() to the stored 04_null.R tables, the known row-name
# difference excepted, else it stops); here its
# summary line is required. Exit 1 on any difference.
# STORED_ROOT / REG_ROOT override the two roots (negative controls only).
# Run from the project root: bash analysis/checks/04zg_step8_regression_compare.sh
set -u
STORED_ROOT=${STORED_ROOT:-results/04_methods}
REG_ROOT=${REG_ROOT:-results/04b_de/regression}
SET_LINE="Set: primary | samples: 11 | formula: primary | legacy: FALSE | SoupX variant: none (default range)"
fail=0
mask() { sed -e '1d' -e '/^[0-9][0-9]* s$/d' "$1"; }
for k in 1 2 3 4 5; do
  a=$STORED_ROOT/seed$k; b=$REG_ROOT/seed$k
  for f in "$a"/*.csv; do
    n=$(basename "$f")
    if cmp -s "$f" "$b/$n"; then echo "seed $k $n identical"; else echo "seed $k $n DIFFERS"; fail=1; fi
  done
  extra=$(comm -13 <(ls "$a") <(ls "$b") | tr '\n' ' ')
  [ -n "$extra" ] && { echo "seed $k extra files: $extra"; fail=1; }
  nset=$(grep -cxF -- "$SET_LINE" "$b/summary.txt")
  nset_a=$(grep -c '^Set: ' "$a/summary.txt")
  ok=1
  [ "$nset" -ne 1 ] && { echo "seed $k regression summary.txt has $nset lines equal to the expected Set line (exactly 1 required)"; ok=0; }
  [ "$nset_a" -ne 0 ] && { echo "seed $k stored summary.txt has $nset_a 'Set: ' lines (none expected)"; ok=0; }
  if [ $ok -eq 1 ] && diff <(mask "$a/summary.txt") <(mask "$b/summary.txt" | awk -v l="$SET_LINE" '$0 == l && !done { done = 1; next } { print }') > /dev/null; then
    echo "seed $k summary.txt identical (timestamp, run time masked; expected Set line dropped on the regression side)"
  else
    echo "seed $k summary.txt DIFFERS"
    diff <(mask "$a/summary.txt") <(mask "$b/summary.txt" | awk -v l="$SET_LINE" '$0 == l && !done { done = 1; next } { print }') | head -20
    fail=1
  fi
done
if grep -q 'reproduces the stored 04_null.R tables in 40 / 40' "$REG_ROOT/null_f0/summary.txt" 2>/dev/null; then
  echo "null_f0 none: 40 / 40 tables identical() to the stored 04_null.R tables"
else echo "null_f0 none: regression line missing"; fail=1; fi
[ $fail -eq 0 ] && echo "REGRESSION PASS" || echo "REGRESSION FAIL"
exit $fail
