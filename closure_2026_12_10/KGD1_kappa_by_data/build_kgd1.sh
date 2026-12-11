#!/usr/bin/env bash
# KGD1: reproduce every Lean output of this lane (KGD1.lean and the two twins).
# Usage: bash build_kgd1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Targeted Mathlib imports only; never imports ChainCert; edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
set -u
O="${1:?usage: build_kgd1.sh <temp dir>}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/KGD1_kappa_by_data
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
"$LEANB" -R "$LANE" -o "$O/KGD1.olean" "$LANE/KGD1.lean" > "$O/KGD1.log" 2>&1
rc=$?; echo "KGD1 exit $rc"
{ echo "# KGD1: #print axioms for every theorem of KGD1.lean (build_kgd1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/KGD1.olean <lane>/KGD1.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/KGD1.log"
  echo "# declarations printed: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/KGD1.log"); lines with sorryAx: $(grep -c sorryAx "$O/KGD1.log")"
  echo "# axiom lines naming anything beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/KGD1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# theorems in the source: $(grep -c -E '^theorem ' "$LANE/KGD1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/KGD1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/KGD1.lean")"
} > "$HERE/kgd1_axioms.out"
[ $rc -eq 0 ] || { cat "$O/KGD1.log"; exit 1; }
{ echo "# KGD1 MUTATE twins: M1 GHY product planted at 1/pi (true 1/(2 pi)); M2 resolving-power width claimed above 0.03 (true below 0.0197). Each must FAIL."
  echo "$HDR"
  for i in 1 2; do
    echo "## M$i"
    "$LEANB" "$LANE/mutate/KGD1_MUTATE_M$i.lean" > "$O/M$i.log" 2>&1; rcm=$?
    echo "first error: $(grep -m1 -E 'error' "$O/M$i.log" | sed "s#$LANE/##")"
    if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import|unknown tactic" "$O/M$i.log"; then echo "IMPORT PROBLEM (twin not valid)"; fi
    if [ $rcm -ne 0 ]; then echo "exit $rcm -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/kgd1_lean_twins.out"
NF=$(grep -c 'FAILS AS REQUIRED' "$HERE/kgd1_lean_twins.out"); NB=$(grep -c 'IMPORT PROBLEM' "$HERE/kgd1_lean_twins.out")
SA=$(grep -c sorryAx "$O/KGD1.log")
echo "sorryAx lines: $SA; twins failing as required: $NF of 2; import problems: $NB"
[ "$SA" = "0" ] && [ "$NF" = "2" ] && [ "$NB" = "0" ] || exit 1
