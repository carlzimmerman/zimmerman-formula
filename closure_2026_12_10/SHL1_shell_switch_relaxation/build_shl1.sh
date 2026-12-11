#!/usr/bin/env bash
# SHL1: reproduce every Lean output of this lane (T1-T4 and the four twins).
# Usage: bash build_shl1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Builds SHL1 from source (Mathlib modules only); never imports ChainCert or bare Mathlib;
# edits no lakefile and no other lane's file. LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_shl1.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
ROOT="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)" || exit 1
HERE="$ROOT/closure_2026_12_10/SHL1_shell_switch_relaxation"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/SHL1_shell_switch_relaxation
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

"$LEANB" -R "$LANE" -o "$O/SHL1.olean" "$LANE/SHL1.lean" > "$O/SHL1.log" 2>&1
rc=$?; echo "SHL1 exit $rc"; [ $rc -eq 0 ] || { cat "$O/SHL1.log"; exit 1; }

# sorryAx is counted only in the log's "depends on axioms" lines, never in header or comment text
{ echo "# SHL1: #print axioms for every declaration of SHL1.lean (build_shl1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/SHL1.olean <lane>/SHL1.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/SHL1.log"
  echo "# declarations with an axioms line: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/SHL1.log"); axiom lines naming sorryAx: $(grep -E 'depends on axioms' "$O/SHL1.log" | grep -c sorryAx)"
  echo "# axiom lines naming anything beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/SHL1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# declarations in the source (theorem/def): $(grep -c -E '^(noncomputable def|theorem|def|abbrev|structure|inductive) ' "$LANE/SHL1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/SHL1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/SHL1.lean")"
} > "$HERE/shl1_axioms.out"

{ echo "# SHL1 MUTATE twins: each must FAIL to compile (nonzero exit, error on the planted claim)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane>/mutate <lane>/mutate/SHL1_MUTATE_M<i>.lean"
  for i in 1 2 3 4; do
    echo "## M$i"
    "$LEANB" -R "$LANE/mutate" "$LANE/mutate/SHL1_MUTATE_M$i.lean" > "$O/M$i.log" 2>&1
    rc=$?
    echo "first error: $(grep -m1 -E 'error' "$O/M$i.log" | sed "s#$LANE/##")"
    if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import|Ambiguous|ambiguous" "$O/M$i.log"; then
      echo "IMPORT / NAME PROBLEM (twin not valid)"; fi
    echo "$rc" > "$O/M$i.rc"
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/shl1_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/shl1_axioms.out" "$HERE/shl1_mutate.out"
rm -f "$HERE"/shl1_*.out.bak
# exit 0 only if SHL1 built, no sorryAx, no axiom beyond the standard three, and every twin exited 1
ok=0
nsorry=$(grep -E 'depends on axioms' "$O/SHL1.log" | grep -c sorryAx)
nextra=$(grep -E 'depends on axioms' "$O/SHL1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')
[ "$nsorry" -eq 0 ] || { echo "sorryAx lines: $nsorry"; ok=1; }
[ "$nextra" -eq 0 ] || { echo "extra axioms: $nextra"; ok=1; }
for i in 1 2 3 4; do
  r=$(cat "$O/M$i.rc"); echo "M$i exit $r"
  [ "$r" -eq 1 ] || ok=1
  if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import" "$O/M$i.log"; then ok=1; fi
done
echo "build_shl1 exit $ok"
exit $ok
