#!/usr/bin/env bash
# TKS1: reproduce every Lean output of this lane (L1-L5 and the four twins).
# Usage: bash build_tks1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Rebuilds FPC1_A6 (FPC1 lane source), DJN1, DJN1_A1 and TKS1 from source; never imports ChainCert or bare Mathlib;
# edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_tks1.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
ROOT="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)" || exit 1
HERE="$ROOT/closure_2026_12_10/TKS1_theta_keyed_stiffness"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/TKS1_theta_keyed_stiffness
DJN=../../closure_2026_12_10/DJN1_dynamic_join
FPC=../../closure_2026_12_10/FPC1_first_principles_chain
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

"$LEANB" -R "$FPC" -o "$O/FPC1_A6.olean" "$FPC/FPC1_A6.lean" > "$O/FPC1_A6.log" 2>&1
rc=$?; echo "FPC1_A6 exit $rc"; [ $rc -eq 0 ] || { cat "$O/FPC1_A6.log"; exit 1; }
"$LEANB" -R "$DJN" -o "$O/DJN1.olean" "$DJN/DJN1.lean" > "$O/DJN1.log" 2>&1
rc=$?; echo "DJN1 exit $rc"; [ $rc -eq 0 ] || { cat "$O/DJN1.log"; exit 1; }
"$LEANB" -R "$DJN" -o "$O/DJN1_A1.olean" "$DJN/DJN1_A1.lean" > "$O/DJN1_A1.log" 2>&1
rc=$?; echo "DJN1_A1 exit $rc"; [ $rc -eq 0 ] || { cat "$O/DJN1_A1.log"; exit 1; }
"$LEANB" -R "$LANE" -o "$O/TKS1.olean" "$LANE/TKS1.lean" > "$O/TKS1.log" 2>&1
rc=$?; echo "TKS1 exit $rc"; [ $rc -eq 0 ] || { cat "$O/TKS1.log"; exit 1; }

# sorryAx is counted only in the log's "depends on axioms" lines, never in header or comment text
{ echo "# TKS1: #print axioms for every declaration of TKS1.lean (build_tks1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/TKS1.olean <lane>/TKS1.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/TKS1.log"
  echo "# declarations with an axioms line: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/TKS1.log"); axiom lines naming sorryAx: $(grep -E 'depends on axioms' "$O/TKS1.log" | grep -c sorryAx)"
  echo "# axiom lines naming anything beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/TKS1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# declarations in the source (theorem/def): $(grep -c -E '^(theorem|def|abbrev|structure|inductive) ' "$LANE/TKS1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/TKS1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/TKS1.lean")"
} > "$HERE/tks1_axioms.out"

{ echo "# TKS1 MUTATE twins: each must FAIL to compile (nonzero exit, error on the planted claim)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/TKS1_MUTATE_M<i>.lean"
  for i in 1 2 3 4; do
    echo "## M$i"
    "$LEANB" "$LANE/mutate/TKS1_MUTATE_M$i.lean" > "$O/M$i.log" 2>&1
    rc=$?
    echo "first error: $(grep -m1 -E 'error' "$O/M$i.log" | sed "s#$LANE/##")"
    if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import|Ambiguous|ambiguous" "$O/M$i.log"; then
      echo "IMPORT / NAME PROBLEM (twin not valid)"; fi
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/tks1_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/tks1_axioms.out" "$HERE/tks1_mutate.out"
rm -f "$HERE"/tks1_*.out.bak
echo "outputs written"
# exit 0 only if TKS1 built (above), no axiom line names sorryAx, and all four twins exited nonzero
SA=$(grep -E 'axiom lines naming sorryAx' "$HERE/tks1_axioms.out" | sed 's/.*sorryAx: //')
NF=$(grep -c 'FAILS AS REQUIRED' "$HERE/tks1_mutate.out")
NB=$(grep -c 'IMPORT / NAME PROBLEM' "$HERE/tks1_mutate.out")
echo "sorryAx lines: $SA; twins failing as required: $NF of 4; import/name problems: $NB"
[ "$SA" = "0" ] && [ "$NF" = "4" ] && [ "$NB" = "0" ] || exit 1
exit 0
