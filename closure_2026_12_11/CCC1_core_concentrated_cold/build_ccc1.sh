#!/usr/bin/env bash
# CCC1: reproduce every Lean output of this lane (CCC1.lean and its MUTATE twin).
# Usage: bash build_ccc1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Builds standalone (lean -R lane -o tmp), as CTS1's build script does; edits no lakefile and no other lane's file.
set -u
O="${1:?usage: build_ccc1.sh <temp dir>}"
mkdir -p "$O"; O="$(cd "$O" && pwd)"
ROOT="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)" || exit 1
HERE="$ROOT/closure_2026_12_11/CCC1_core_concentrated_cold"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_11/CCC1_core_concentrated_cold
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"; LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
cp "$LANE/CCC1.lean" "$O/CCC1_ax.lean"
grep -E '^theorem ' "$LANE/CCC1.lean" | awk '{print "#print axioms CCC1." $2}' >> "$O/CCC1_ax.lean"
"$LEANB" -R "$O" -o "$O/CCC1_ax.olean" "$O/CCC1_ax.lean" > "$O/CCC1.log" 2>&1
rc=$?; echo "CCC1 exit $rc"
{ echo "# CCC1: #print axioms for every theorem of CCC1.lean (build_ccc1.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/CCC1.lean + #print axioms lines -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/CCC1.log"
  echo "# theorems with an axioms line: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/CCC1.log") of $(grep -c -E '^theorem ' "$LANE/CCC1.lean")"
  echo "# axiom lines naming sorryAx: $(grep -E 'depends on axioms' "$O/CCC1.log" | grep -c sorryAx)"
  echo "# axiom lines naming anything beyond propext, Classical.choice, Quot.sound: $(grep -E 'depends on axioms' "$O/CCC1.log" | sed 's/.*axioms: //' | tr -d '[] ' | tr ',' '\n' | grep -v -c -E '^(propext|Classical.choice|Quot.sound)$')"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/CCC1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/CCC1.lean")"
} > "$HERE/ccc1_axioms.out"
[ $rc -eq 0 ] || { cat "$O/CCC1.log" | head -60; }
{ echo "# CCC1 MUTATE twin: must FAIL to compile (nonzero exit, errors on the planted claims)."
  echo "$HDR"
  "$LEANB" "$LANE/mutate/CCC1_MUTATE.lean" > "$O/M.log" 2>&1; mrc=$?
  echo "errors: $(grep -c 'error' "$O/M.log")"
  grep -E 'error' "$O/M.log" | sed "s#.*CCC1_MUTATE.lean:#line #" | cut -c1-160
  if grep -q -E "unknown (module|package)|object file .* does not exist|unknown import" "$O/M.log"; then echo "IMPORT PROBLEM (twin not valid)"; fi
  if [ $mrc -ne 0 ]; then echo "exit $mrc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
} > "$HERE/ccc1_mutate_lean.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/ccc1_axioms.out" "$HERE/ccc1_mutate_lean.out"; rm -f "$HERE"/ccc1_*.out.bak
echo done
