#!/usr/bin/env bash
# DJN1 (dynamic join): reproduce every Lean output of this lane.
# Usage: bash build_djn1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# DJN1.lean imports the FPC1 lane's FPC1_A6 (rebuilt here from its source) and targeted Mathlib modules; never imports
# ChainCert or bare Mathlib; edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_djn1.sh <temp dir>}"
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

# 0. the imported FPC1_A6, rebuilt from the FPC1 lane's source
"$LEANB" -R "$FPC" -o "$O/FPC1_A6.olean" "$FPC/FPC1_A6.lean" > "$O/FPC1_A6.log" 2>&1
rc0=$?
echo "FPC1_A6 exit $rc0"
[ $rc0 -eq 0 ] || { cat "$O/FPC1_A6.log"; exit 1; }

# 1. the main file's olean
"$LEANB" -R "$LANE" -o "$O/DJN1.olean" "$LANE/DJN1.lean" > "$O/DJN1.log" 2>&1
rc=$?
echo "DJN1 exit $rc"
[ $rc -eq 0 ] || { cat "$O/DJN1.log"; exit 1; }

# 2. axioms of every declaration of DJN1.lean
{ echo "# DJN1: #print axioms for every declaration of DJN1.lean (build_djn1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/DJN1.olean <lane>/DJN1.lean -> exit $rc"
  grep -A1 "depends on axioms\|does not depend on any axioms" "$O/DJN1.log" | grep -v "^--$"
  echo "# declarations: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/DJN1.log"); lines with sorryAx: $(grep -c sorryAx "$O/DJN1.log")"
  echo "# declarations in the source (theorem/def/abbrev/structure/inductive): $(grep -c -E '^(theorem|def|abbrev|structure|inductive) ' "$LANE/DJN1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/DJN1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/DJN1.lean")"
} > "$HERE/djn1_axioms.out"

# 3. MUTATE twins: each must FAIL to compile, on the planted claim (the import of the main olean succeeds)
{ echo "# DJN1 MUTATE twins: each must FAIL to compile (nonzero exit, error on the planted claim)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/DJN1_MUTATE_M<i>.lean"
  for i in 1 2 3; do
    echo "## M$i"
    "$LEANB" "$LANE/mutate/DJN1_MUTATE_M$i.lean" > "$O/M$i.log" 2>&1
    rc=$?
    grep -E "error|⊢" "$O/M$i.log" | sed "s#$LANE/##"
    if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import" "$O/M$i.log"; then
      echo "IMPORT PROBLEM (twin not valid)"; fi
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/djn1_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/djn1_axioms.out" "$HERE/djn1_mutate.out"
rm -f "$HERE"/djn1_*.out.bak
echo done
