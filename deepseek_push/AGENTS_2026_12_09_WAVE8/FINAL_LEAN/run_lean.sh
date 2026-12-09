#!/bin/sh
# Recompile FINAL_CLOSURE (expect exit 0) and its mutant (expect exit 1).
# Run from fable_independent_2026/lean_2026, or anywhere: the script cd's itself there.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LEAN_DIR=$(cd "$HERE/../../../fable_independent_2026/lean_2026" && pwd)
cd "$LEAN_DIR" || exit 2

echo "== FINAL_CLOSURE.lean (expect exit 0)"
lake env lean "$HERE/FINAL_CLOSURE.lean" > "$HERE/FINAL_CLOSURE_lean.out" 2>&1
MAIN=$?
echo "main exit=$MAIN"

echo "== FINAL_CLOSURE_MUTATE.lean (expect exit 1)"
lake env lean "$HERE/FINAL_CLOSURE_MUTATE.lean" > "$HERE/FINAL_CLOSURE_MUTATE_lean.out" 2>&1
MUT=$?
echo "mutant exit=$MUT"

echo "== axiom audit of the main log (non-allowed lines, should be none)"
grep 'depends on axioms' "$HERE/FINAL_CLOSURE_lean.out" \
  | grep -v '\[propext, Classical.choice, Quot.sound\]' \
  | grep -v '\[propext, Quot.sound\]'

if [ "$MAIN" -ne 0 ]; then echo "FAIL: main did not compile"; exit 1; fi
if [ "$MUT" -ne 1 ]; then echo "FAIL: mutant did not bite (exit $MUT, expected 1)"; exit 1; fi
echo "PASS: main 0, mutant 1"
