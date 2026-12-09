#!/bin/sh
# G11A_FIRST Lean gate: G11A.lean must compile (exit 0) with clean axioms; G11A_MUTATE.lean must fail.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LEAN_DIR="$HERE/../../../fable_independent_2026/lean_2026"
cd "$LEAN_DIR" || { echo "lean dir not found"; exit 1; }

echo "== G11A.lean =="
lake env lean "$HERE/G11A.lean" > "$HERE/G11A_lean.out" 2>&1
RC=$?
cat "$HERE/G11A_lean.out"
echo "exit $RC"
if [ "$RC" -ne 0 ]; then echo "MUTANT-LIKE: G11A.lean does not compile"; exit 1; fi

if grep -E "^'G11A\.(esd_ceiling|esd_ceiling_charge|bp_ge_quarter|bin1_ceiling_lt_two_sigma|bin2_ceiling_lt_two_sigma|bin4_ceiling_gt_two_sigma|no_profile_reaches_bin1)' depends on axioms:" "$HERE/G11A_lean.out" \
   | grep -vE "\[propext(, Classical\.choice)?(, Quot\.sound)?\]"; then
  echo "UNCLEAN AXIOMS"; exit 1
fi
echo "axioms clean (subset of propext, Classical.choice, Quot.sound)"

echo "== G11A_MUTATE.lean =="
lake env lean "$HERE/G11A_MUTATE.lean" > "$HERE/G11A_MUTATE_lean.out" 2>&1
RC=$?
tail -5 "$HERE/G11A_MUTATE_lean.out"
echo "exit $RC"
if [ "$RC" -eq 0 ]; then echo "THE MUTANT PASSED: no bite"; exit 1; fi
echo "G11A_FIRST Lean gate PASS"
