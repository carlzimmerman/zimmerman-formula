#!/usr/bin/env bash
# FPC1 addendum A15 (FS): reproduce every Lean output of this addendum from source.
# Usage: bash build_fs.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# Never imports ChainCert or bare Mathlib; does not edit lakefile.toml, any lane file, or the BHS1 / BHR1 files
# (they are compiled unedited into the temp dir). LEAN_NUM_THREADS=2.
# `lake env` puts the shared build directory ahead of a custom path, so the lean binary is called directly with
# LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_fs.sh <temp dir>}"
mkdir -p "$O/BHS1"
O="$(cd "$O" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/FPC1_first_principles_chain
BHR=../../closure_2026_12_10/BHR1_black_hole_relations
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$O:$BASE"
HDR="# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."

run() { # name olean source root
  "$LEANB" -R "$4" -o "$2" "$3" > "$O/$1.log" 2>&1
  rc=$?
  echo "$1 exit $rc"
  [ $rc -eq 0 ] || { cat "$O/$1.log"; exit 1; }
}

# 1. oleans in dependency order: the lane files, A9, A11, BHS1's three committed modules (root = lean_2026; the
#    umbrella BHS1.lean is not used), BHR1, A8, then this addendum
for n in FPC1 FPC1_A1 FPC1_A2 FPC1_A5 FPC1_A6 FPC1_CLOSED FPC1_A9 FPC1_A11; do
  run "$n" "$O/$n.olean" "$LANE/$n.lean" "$LANE"
done
for n in Stealth Horizons FarZone; do run "BHS1_$n" "$O/BHS1/$n.olean" "BHS1/$n.lean" .; done
run BHR1 "$O/BHR1.olean" "$BHR/BHR1.lean" "$BHR"
run FPC1_BH "$O/FPC1_BH.olean" "$LANE/FPC1_BH.lean" "$LANE"
run FPC1_FS "$O/FPC1_FS.olean" "$LANE/FPC1_FS.lean" "$LANE"

# 2. axioms of every declaration of FPC1_FS.lean
{ echo "# FPC1 A15 (FS): #print axioms for every declaration of FPC1_FS.lean (build_fs.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/FPC1_FS.olean <lane>/FPC1_FS.lean"
  grep -E "depends on axioms|does not depend on any axioms" "$O/FPC1_FS.log"
  echo "# declarations: $(grep -c -E 'depends on axioms|does not depend on any axioms' "$O/FPC1_FS.log"); lines with sorryAx: $(grep -c sorryAx "$O/FPC1_FS.log")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/FPC1_FS.log")"
  echo "# sorry / axiom / native_decide in FPC1_FS.lean: $(grep -c -E '\bsorry\b|^axiom|native_decide' "$HERE/FPC1_FS.lean")"
} > "$HERE/fpc1_fs_axioms.out"

# 3. the premise ledger, machine-derived: #print FPC1FS.StaticPremises
{ echo "# FPC1 A15 (FS): #print FPC1FS.StaticPremises (build_fs.sh)"
  echo "$HDR"
  grep -v -E "depends on axioms|does not depend on any axioms" "$O/FPC1_FS.log"
} > "$HERE/fpc1_fs_premises.out"

# 4. MUTATE twins: each must FAIL to compile
{ echo "# FPC1 A15 (FS) MUTATE twins: each must FAIL to compile (nonzero exit, error lines)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/FPC1_FS_MUTATE_M<i>.lean"
  for i in 1 2 3; do
    echo "## FS-M$i"
    "$LEANB" "$LANE/mutate/FPC1_FS_MUTATE_M$i.lean" > "$O/FSM$i.log" 2>&1
    rc=$?
    grep -E "error|⊢" "$O/FSM$i.log" | sed "s#$LANE/##"
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/fpc1_fs_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/fpc1_fs_axioms.out" "$HERE/fpc1_fs_premises.out" "$HERE/fpc1_fs_mutate.out"
rm -f "$HERE"/fpc1_fs_*.out.bak
echo done
