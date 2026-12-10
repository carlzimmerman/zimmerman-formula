#!/usr/bin/env bash
# DJN1 addendum A1: reproduce every Lean output of this addendum.
# Usage: bash build_djn1_a1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# Rebuilds FPC1_A6 (FPC1 lane source), DJN1 and DJN1_A1 from source; never imports ChainCert or bare Mathlib; edits no
# lakefile and no other lane's file. LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_djn1_a1.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/DJN1_dynamic_join
FPC=../../closure_2026_12_10/FPC1_first_principles_chain
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

"$LEANB" -R "$FPC" -o "$O/FPC1_A6.olean" "$FPC/FPC1_A6.lean" > "$O/FPC1_A6.log" 2>&1
rc=$?; echo "FPC1_A6 exit $rc"; [ $rc -eq 0 ] || { cat "$O/FPC1_A6.log"; exit 1; }
"$LEANB" -R "$LANE" -o "$O/DJN1.olean" "$LANE/DJN1.lean" > "$O/DJN1.log" 2>&1
rc=$?; echo "DJN1 exit $rc"; [ $rc -eq 0 ] || { cat "$O/DJN1.log"; exit 1; }
"$LEANB" -R "$LANE" -o "$O/DJN1_A1.olean" "$LANE/DJN1_A1.lean" > "$O/DJN1_A1.log" 2>&1
rc=$?; echo "DJN1_A1 exit $rc"; [ $rc -eq 0 ] || { cat "$O/DJN1_A1.log"; exit 1; }

# axioms of every declaration of DJN1_A1.lean (sorryAx counted in the log's axiom lines only, not in header text)
{ echo "# DJN1 A1: #print axioms for every declaration of DJN1_A1.lean (build_djn1_a1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/DJN1_A1.olean <lane>/DJN1_A1.lean -> exit $rc"
  grep -A1 "depends on axioms\|does not depend on any axioms" "$O/DJN1_A1.log" | grep -v "^--$"
  echo "# declarations: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/DJN1_A1.log"); axiom lines naming sorryAx: $(grep -E 'depends on axioms' "$O/DJN1_A1.log" | grep -c sorryAx)"
  echo "# declarations in the source (theorem/def): $(grep -c -E '^(theorem|def|abbrev|structure|inductive) ' "$LANE/DJN1_A1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/DJN1_A1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/DJN1_A1.lean")"
} > "$HERE/djn1_a1_axioms.out"

{ echo "# DJN1 A1 MUTATE twins: each must FAIL to compile (nonzero exit, error on the planted claim)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/DJN1_A1_MUTATE_M<i>.lean"
  for i in 1 2 3 4; do
    echo "## A1-M$i"
    "$LEANB" "$LANE/mutate/DJN1_A1_MUTATE_M$i.lean" > "$O/A1M$i.log" 2>&1
    rc=$?
    grep -E "error|⊢" "$O/A1M$i.log" | sed "s#$LANE/##"
    if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import|Ambiguous" "$O/A1M$i.log"; then
      echo "IMPORT / NAME PROBLEM (twin not valid)"; fi
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/djn1_a1_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/djn1_a1_axioms.out" "$HERE/djn1_a1_mutate.out"
rm -f "$HERE"/djn1_a1_*.out.bak
echo done
