#!/usr/bin/env bash
# V4K2: reproduce every Lean output of this lane (V4K2.lean and the two twins).
# Usage: bash build_v4k2.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Targeted Mathlib imports only; never imports ChainCert; edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
set -u
O="${1:?usage: build_v4k2.sh <temp dir>}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/V4K2_kdbi_tidal_gate_a0
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
"$LEANB" -R "$LANE" -o "$O/V4K2.olean" "$LANE/V4K2.lean" > "$O/V4K2.log" 2>&1
rc=$?; echo "V4K2 exit $rc"
{ echo "# V4K2: #print axioms for every theorem of V4K2.lean (build_v4k2.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/V4K2.olean <lane>/V4K2.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/V4K2.log"
  echo "# declarations printed: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/V4K2.log"); lines with sorryAx: $(grep -c sorryAx "$O/V4K2.log")"
  echo "# axiom lines naming anything beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/V4K2.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# theorems in the source: $(grep -c -E '^theorem ' "$LANE/V4K2.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/V4K2.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/V4K2.lean")"
} > "$HERE/v4k2_axioms.out"
[ $rc -eq 0 ] || { cat "$O/V4K2.log"; exit 1; }
{ echo "# V4K2 MUTATE twins: M1 point-mass sum planted at 9 (true 6); M2 destabilising sign claimed at tau = 1/4 (true threshold 1/2). Each must FAIL."
  echo "$HDR"
  for i in 1 2; do
    echo "## M$i"
    "$LEANB" "$LANE/mutate/V4K2_MUTATE_M$i.lean" > "$O/M$i.log" 2>&1; rcm=$?
    echo "first error: $(grep -m1 -E 'error' "$O/M$i.log" | sed "s#$LANE/##")"
    if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import|unknown tactic" "$O/M$i.log"; then echo "IMPORT PROBLEM (twin not valid)"; fi
    if [ $rcm -ne 0 ]; then echo "exit $rcm -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/v4k2_lean_twins.out"
NF=$(grep -c 'FAILS AS REQUIRED' "$HERE/v4k2_lean_twins.out"); NB=$(grep -c 'IMPORT PROBLEM' "$HERE/v4k2_lean_twins.out")
SA=$(grep -c sorryAx "$O/V4K2.log")
echo "sorryAx lines: $SA; twins failing as required: $NF of 2; import problems: $NB"
[ "$SA" = "0" ] && [ "$NF" = "2" ] && [ "$NB" = "0" ] || exit 1
