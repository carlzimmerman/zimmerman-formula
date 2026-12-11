#!/usr/bin/env bash
# DBI1 (DBI depth bound): reproduce every Lean output of this lane.
# Usage: bash build_dbi1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# DBI1.lean imports two targeted Mathlib modules only; never imports ChainCert or bare Mathlib; edits no lakefile and
# no other lane's file. LEAN_NUM_THREADS=2. `lake env` resets LEAN_PATH, so the lean binary is called directly.
set -u
O="${1:?usage: build_dbi1.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/DBI1_saturating_cold_wall
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

"$LEANB" -R "$LANE" -o "$O/DBI1.olean" "$LANE/DBI1.lean" > "$O/DBI1.log" 2>&1
rc=$?
echo "DBI1 exit $rc"
{ echo "# DBI1: #print axioms for every theorem of DBI1.lean (build_dbi1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/DBI1.olean <lane>/DBI1.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/DBI1.log"
  echo "# declarations printed: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/DBI1.log"); lines with sorryAx: $(grep -c sorryAx "$O/DBI1.log")"
  echo "# theorems in the source: $(grep -c -E '^theorem ' "$LANE/DBI1.lean"); defs: $(grep -c -E '^noncomputable def ' "$LANE/DBI1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/DBI1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/DBI1.lean")"
} > "$HERE/dbi1_axioms.out"
[ $rc -eq 0 ] || { cat "$O/DBI1.log"; exit 1; }

{ echo "# DBI1 MUTATE twin: the bound halved to c_F^2 (R^2-1)/4 (false: the supremum is (R^2-1)/2). Must FAIL to compile."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/DBI1_MUTATE.lean"
  "$LEANB" "$LANE/mutate/DBI1_MUTATE.lean" > "$O/M.log" 2>&1
  rcm=$?
  grep -E "error" "$O/M.log" | sed "s#$LANE/##" | head -20
  if [ $rcm -ne 0 ]; then echo "exit $rcm -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
} > "$HERE/dbi1_mutate.out"
echo done
