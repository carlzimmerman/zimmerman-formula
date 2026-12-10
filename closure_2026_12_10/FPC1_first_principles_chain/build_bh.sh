#!/usr/bin/env bash
# FPC1 addendum A8 (BH): reproduce every Lean output of this addendum.
# Usage: bash build_bh.sh <temp dir for oleans and logs>
# Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
# Never imports ChainCert or bare Mathlib; does not edit lakefile.toml, any lane file, or the BHS1 / BHR1 files
# (they are compiled unedited into the temp dir). LEAN_NUM_THREADS=2.
# `lake env` resets LEAN_PATH, so the lean binary is called directly with LEAN_PATH = <temp dir> + lake's path.
set -u
O="${1:?usage: build_bh.sh <temp dir>}"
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

# 1. oleans in dependency order: the lane files, BHS1's three committed modules Stealth, Horizons, FarZone
#    (root = lean_2026; the umbrella BHS1.lean is not used), BHR1, then the A8 file
for n in FPC1 FPC1_A1 FPC1_A2 FPC1_A5 FPC1_A6 FPC1_CLOSED; do run "$n" "$O/$n.olean" "$LANE/$n.lean" "$LANE"; done
for n in Stealth Horizons FarZone; do run "BHS1_$n" "$O/BHS1/$n.olean" "BHS1/$n.lean" .; done
run BHR1 "$O/BHR1.olean" "$BHR/BHR1.lean" "$BHR"
run FPC1_BH "$O/FPC1_BH.olean" "$LANE/FPC1_BH.lean" "$LANE"

# 2. axioms of every declaration of FPC1_BH.lean
{ echo "# FPC1 A8 (BH): #print axioms for every declaration of FPC1_BH.lean (build_bh.sh)"
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/FPC1_BH.olean <lane>/FPC1_BH.lean"
  grep "depends on axioms" "$O/FPC1_BH.log"
  echo "# declarations: $(grep -c 'depends on axioms' "$O/FPC1_BH.log"); lines with sorryAx: $(grep -c sorryAx "$O/FPC1_BH.log")"
  echo "# errors / warnings in the build log: $(grep -c -E 'error|warning' "$O/FPC1_BH.log")"
  echo "# sorry / axiom / native_decide in FPC1_BH.lean: $(grep -c -E '\bsorry\b|^axiom|native_decide' "$HERE/FPC1_BH.lean")"
} > "$HERE/fpc1_bh_axioms.out"

# 3. the premise ledger, machine-derived: #print BHPremises and StealthEqs
{ echo "# FPC1 A8 (BH): #print BHPremises and its nested structure StealthEqs (build_bh.sh)"
  echo "$HDR"
  grep -v "depends on axioms" "$O/FPC1_BH.log"
} > "$HERE/fpc1_bh_premises.out"

# 4. MUTATE twins: each must FAIL to compile
{ echo "# FPC1 A8 (BH) MUTATE twins: each must FAIL to compile (nonzero exit, error lines)."
  echo "$HDR"
  echo "# command: LEAN_PATH=<tmp>:\$(lake env printenv LEAN_PATH) lean <lane>/mutate/FPC1_BH_MUTATE_M<i>.lean"
  for i in 1 2 3; do
    echo "## B-M$i"
    "$LEANB" "$LANE/mutate/FPC1_BH_MUTATE_M$i.lean" > "$O/BM$i.log" 2>&1
    rc=$?
    grep -E "error|⊢" "$O/BM$i.log" | sed "s#$LANE/##"
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (TWIN DID NOT BITE)"; fi
  done
} > "$HERE/fpc1_bh_mutate.out"
sed -i.bak "s#$O#<tmp>#g" "$HERE/fpc1_bh_axioms.out" "$HERE/fpc1_bh_premises.out" "$HERE/fpc1_bh_mutate.out"
rm -f "$HERE"/fpc1_bh_*.out.bak
echo done
