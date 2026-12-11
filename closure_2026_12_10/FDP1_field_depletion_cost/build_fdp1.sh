#!/usr/bin/env bash
# FDP1: reproduce every Lean output of this lane (FDP1.lean and its MUTATE twin).
# Usage: bash build_fdp1.sh <temp dir for logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Targeted Mathlib imports only; edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
set -u
O="${1:?usage: build_fdp1.sh <temp dir>}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/FDP1_field_depletion_cost
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
cp "$LANE/FDP1.lean" "$O/FDP1_ax.lean"
grep -E '^theorem ' "$LANE/FDP1.lean" | awk '{print "#print axioms FDP1." $2}' >> "$O/FDP1_ax.lean"
"$LEANB" "$O/FDP1_ax.lean" > "$O/FDP1.log" 2>&1
rc=$?
{ echo "# FDP1: lean FDP1.lean with #print axioms for every theorem (build_fdp1.sh) -> exit $rc"
  echo "# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
  grep -E "depends on axioms|does not depend on any axioms" "$O/FDP1.log"
  echo "# declarations printed: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/FDP1.log"); theorems in the source: $(grep -c -E '^theorem ' "$LANE/FDP1.lean")"
  echo "# axiom names beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/FDP1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# errors in the build log: $(grep -c -E 'error' "$O/FDP1.log"); sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/FDP1.lean")"
} > "$HERE/FDP1_lean.out"
"$LEANB" "$LANE/FDP1_MUTATE.lean" > "$O/FDP1_MUTATE.log" 2>&1
mrc=$?
{ echo "# FDP1 MUTATE twin (lock sign flipped in relative_accel): lean FDP1_MUTATE.lean -> exit $mrc (must be nonzero)"
  grep -E "error" "$O/FDP1_MUTATE.log" | sed "s#$O#<tmp>#g; s#\.\./\.\./closure_2026_12_10/FDP1_field_depletion_cost/##g"
} > "$HERE/FDP1_MUTATE_lean.out"
echo "FDP1 exit $rc; MUTATE exit $mrc"
[ $rc -eq 0 ] && [ $mrc -ne 0 ]
