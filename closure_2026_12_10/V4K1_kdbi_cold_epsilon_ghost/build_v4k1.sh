#!/usr/bin/env bash
# V4K1: reproduce every Lean output of this lane.
# Usage: bash build_v4k1.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# Compiles the record's DBI1.lean unchanged into the temp dir, then V4K1.lean (imports DBI1 only, which imports two
# targeted Mathlib modules); never imports ChainCert or bare Mathlib; edits no lakefile and no other lane's file.
set -u
O="${1:?usage: build_v4k1.sh <temp dir>}"
mkdir -p "$O"
O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/V4K1_kdbi_cold_epsilon_ghost
DBI=../../closure_2026_12_10/DBI1_saturating_cold_wall
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

"$LEANB" -R "$DBI" -o "$O/DBI1.olean" "$DBI/DBI1.lean" > "$O/DBI1.log" 2>&1
rd=$?; echo "DBI1 (record, unchanged) exit $rd"
[ $rd -eq 0 ] || { cat "$O/DBI1.log"; exit 1; }
"$LEANB" -R "$LANE" -o "$O/V4K1.olean" "$LANE/V4K1.lean" > "$O/V4K1.log" 2>&1
rc=$?
echo "V4K1 exit $rc"
{ echo "# V4K1: #print axioms for every theorem of V4K1.lean (build_v4k1.sh)"
  echo "$HDR"
  echo "# DBI1.lean (record, sha256 $(shasum -a 256 "$DBI/DBI1.lean" | cut -c1-16)...) compiled unchanged -> exit $rd"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/V4K1.olean <lane>/V4K1.lean -> exit $rc"
  grep -E "depends on axioms|does not depend on any axioms" "$O/V4K1.log"
  echo "# declarations printed: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/V4K1.log"); lines with sorryAx: $(grep -c sorryAx "$O/V4K1.log")"
  echo "# theorems in the source: $(grep -c -E '^theorem ' "$LANE/V4K1.lean"); defs: $(grep -c -E '^noncomputable def ' "$LANE/V4K1.lean")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/V4K1.log")"
  echo "# sorry / native_decide / axiom declarations in the source: $(grep -c -E 'sorry|native_decide|^axiom' "$LANE/V4K1.lean")"
} > "$HERE/v4k1_axioms.out"
[ $rc -eq 0 ] || { cat "$O/V4K1.log"; exit 1; }

for T in L2_reversed G3_reversed; do
  { echo "# V4K1 MUTATE twin $T (mutate/V4K1_MUTATE_$T.lean). Must FAIL to compile."
    echo "$HDR"
    "$LEANB" "$LANE/mutate/V4K1_MUTATE_$T.lean" > "$O/M_$T.log" 2>&1
    rcm=$?
    grep -E "error" "$O/M_$T.log" | sed "s#$LANE/##" | head -10
    if [ $rcm -ne 0 ]; then echo "exit $rcm -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  } > "$HERE/v4k1_lean_twin_$T.out"
done
echo done
