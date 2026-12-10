#!/usr/bin/env bash
# FPC1 addendum A13 (INT): reproduce every Lean output of this addendum.
# Usage: bash build_a13.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# FPC1_A13.lean imports FPC1_A1 (built here from source, after FPC1) and targeted Mathlib modules; never imports
# ChainCert or bare Mathlib; does not edit lakefile.toml or any lane file. LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_a13.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/FPC1_first_principles_chain
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

# 1. the oleans of FPC1 and FPC1_A1 from source, then the main file's olean
for n in FPC1 FPC1_A1; do
  "$LEANB" -R "$LANE" -o "$O/$n.olean" "$LANE/$n.lean" > "$O/$n.log" 2>&1
  rc=$?
  echo "$n exit $rc"
  [ $rc -eq 0 ] || { cat "$O/$n.log"; exit 1; }
done
"$LEANB" -R "$LANE" -o "$O/FPC1_A13.olean" "$LANE/FPC1_A13.lean" > "$O/FPC1_A13.log" 2>&1
rc=$?
echo "FPC1_A13 exit $rc"
[ $rc -eq 0 ] || { cat "$O/FPC1_A13.log"; exit 1; }

# 2. axioms of every declaration of FPC1_A13.lean
{ echo "# FPC1 A13 (INT): #print axioms for every declaration of FPC1_A13.lean (build_a13.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/FPC1_A13.olean <lane>/FPC1_A13.lean -> exit $rc"
  grep -A1 "depends on axioms\|does not depend on any axioms" "$O/FPC1_A13.log" | grep -v "^--$"
  echo "# declarations: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/FPC1_A13.log"); lines with sorryAx: $(grep -c sorryAx "$O/FPC1_A13.log")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/FPC1_A13.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/FPC1_A13.lean")"
} > "$HERE/fpc1_a13_axioms.out"

# 3. MUTATE twins: each must FAIL to compile, on the planted claim (the import of the main olean succeeds)
{ echo "# FPC1 A13 (INT) MUTATE twins: each must FAIL to compile (nonzero exit, error on the planted claim)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/FPC1_A13_MUTATE_M<i>.lean"
  for i in 1 2 3; do
    echo "## I-M$i"
    "$LEANB" "$LANE/mutate/FPC1_A13_MUTATE_M$i.lean" > "$O/M$i.log" 2>&1
    rc=$?
    grep -E "error|⊢" "$O/M$i.log" | sed "s#$LANE/##"
    if grep -q -E "unknown (module|package)|object file .* does not exist|import" "$O/M$i.log"; then
      echo "IMPORT PROBLEM (twin not valid)"; fi
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/fpc1_a13_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/fpc1_a13_axioms.out" "$HERE/fpc1_a13_mutate.out"
rm -f "$HERE"/fpc1_a13_*.out.bak
echo done
