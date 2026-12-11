#!/usr/bin/env bash
# EGR1: reproduce every Lean output of this lane (E1-E10 and the four twins).
# Usage: bash build_egr1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# EGR1 imports Mathlib modules only (no record file), so only EGR1 itself is built from source into the temp dir;
# never imports ChainCert or bare Mathlib; edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_egr1.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
ROOT="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)" || exit 1
HERE="$ROOT/closure_2026_12_10/EGR1_expansion_gradient_regulator"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/EGR1_expansion_gradient_regulator
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

"$LEANB" -R "$LANE" -o "$O/EGR1.olean" "$LANE/EGR1.lean" > "$O/EGR1.log" 2>&1
rc=$?; echo "EGR1 exit $rc"; [ $rc -eq 0 ] || { sed "s#$LANE/##" "$O/EGR1.log"; exit 1; }

# sorryAx is counted only in the log's "depends on axioms" lines, never in header or comment text
{ echo "# EGR1: #print axioms for every declaration of EGR1.lean (build_egr1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/EGR1.olean <lane>/EGR1.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/EGR1.log"
  echo "# declarations with an axioms line: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/EGR1.log"); axiom lines naming sorryAx: $(grep -E 'depends on axioms' "$O/EGR1.log" | grep -c sorryAx)"
  echo "# axiom lines naming anything beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/EGR1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# declarations in the source (theorem/def): $(grep -c -E '^(theorem|def|noncomputable def|abbrev|structure|inductive) ' "$LANE/EGR1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/EGR1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/EGR1.lean")"
} > "$HERE/egr1_axioms.out"

{ echo "# EGR1 MUTATE twins: each must FAIL to compile (nonzero exit, error on the planted claim)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/EGR1_TWIN_M<i>.lean"
  for i in 1 2 3 4; do
    echo "## M$i"
    [ -f "$LANE/mutate/EGR1_TWIN_M$i.lean" ] || { echo "IMPORT / NAME PROBLEM (twin file missing)"; continue; }
    "$LEANB" "$LANE/mutate/EGR1_TWIN_M$i.lean" > "$O/M$i.log" 2>&1
    rc=$?
    echo "first error: $(grep -m1 -E 'error' "$O/M$i.log" | sed -e "s#$LANE/##" -e "s#$ROOT/##" -e "s#$O#<tmp>#g")"
    if grep -q -E "unknown (module|package|identifier|constant)|object file .* does not exist|unknown import|Ambiguous|ambiguous" "$O/M$i.log"; then
      echo "IMPORT / NAME PROBLEM (twin not valid)"; fi
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/egr1_twins.out"
sed -i.bak -e "s#$O#<tmp>#g" -e "s#$ROOT/##g" "$HERE/egr1_axioms.out" "$HERE/egr1_twins.out"
rm -f "$HERE"/egr1_axioms.out.bak "$HERE"/egr1_twins.out.bak
echo "outputs written"
# exit 0 only if EGR1 built with no error or warning, no axiom line names sorryAx or a non-standard axiom,
# and all four twins exited nonzero with no import / name problem
SA=$(grep -E 'axiom lines naming sorryAx' "$HERE/egr1_axioms.out" | sed 's/.*sorryAx: //')
NA=$(grep -E 'axiom lines naming anything beyond' "$HERE/egr1_axioms.out" | sed 's/.*Quot.sound: //')
EW=$(grep -E 'errors / warnings in the build log' "$HERE/egr1_axioms.out" | sed 's/.*build log: //')
NF=$(grep -c 'FAILS AS REQUIRED' "$HERE/egr1_twins.out")
NB=$(grep -c 'IMPORT / NAME PROBLEM' "$HERE/egr1_twins.out")
echo "sorryAx lines: $SA; non-standard axiom names: $NA; build errors/warnings: $EW; twins failing as required: $NF of 4; import/name problems: $NB"
[ "$SA" = "0" ] && [ "$NA" = "0" ] && [ "$EW" = "0" ] && [ "$NF" = "4" ] && [ "$NB" = "0" ] || exit 1
exit 0
