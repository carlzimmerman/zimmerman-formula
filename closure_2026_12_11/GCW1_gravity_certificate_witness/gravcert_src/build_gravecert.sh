#!/usr/bin/env bash
# GRAVCERT complete build from ZERO oleans: FPC1 A16 chain + BHS1 A5/A6 + GRAVCERT, axioms,
# mutants, K0/K1.  Usage: bash build_gravecert.sh <out dir>
# Own folder only; no lakefile edit; lean called directly; LEAN_PATH = out dir + lake's path.
set -u
OUT="${1:?usage: build_gravecert.sh <out dir>}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../../.." && pwd)"
OUT="$(mkdir -p "$OUT" && cd "$OUT" && pwd)"
[ "$OUT" != "$HERE" ] || { echo "refusing to wipe the source directory"; exit 1; }
rm -rf "$OUT"/* 2>/dev/null
mkdir -p "$OUT/BHS1"
cd "$HERE/../../../fable_independent_2026/lean_2026" || exit 1
LANE=../../closure_2026_12_10/FPC1_first_principles_chain
BHR=../../closure_2026_12_10/BHR1_black_hole_relations
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$OUT:$BASE"
HDR="# GRAVCERT. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."

echo "$HDR" > "$OUT/GRAVCERT_build.out"
echo "# lean: $LEANB" >> "$OUT/GRAVCERT_build.out"
echo "# LEAN_PATH = <out>:<lake>" >> "$OUT/GRAVCERT_build.out"
echo "# zero-olean build: $OUT emptied before the run" >> "$OUT/GRAVCERT_build.out"

run() { # name olean source root
  local t0=$(date +%s)
  "$LEANB" -R "$4" -o "$2" "$3" > "$OUT/$1.log" 2>&1
  local rc=$?
  local t1=$(date +%s)
  echo "$1 exit $rc ${t1}s" >> "$OUT/GRAVCERT_build.out"
  echo "$1 exit $rc ${t1}s $((t1-t0))s"
  [ $rc -eq 0 ] || { tail -40 "$OUT/$1.log"; exit 1; }
}

# 1. FPC1 A16 dependency chain
for n in FPC1 FPC1_A1 FPC1_A2 FPC1_A5 FPC1_A6 FPC1_CLOSED FPC1_A9 FPC1_A11; do
  run "$n" "$OUT/$n.olean" "$LANE/$n.lean" "$LANE"
done
for n in Stealth Horizons FarZone; do run "BHS1_$n" "$OUT/BHS1/$n.olean" "BHS1/$n.lean" .; done
run BHR1 "$OUT/BHR1.olean" "$BHR/BHR1.lean" "$BHR"
for n in FPC1_BH FPC1_FS FPC1_A10 FPC1_A14 FPC1_A13 FPC1_A12 FPC1_FULL; do
  run "$n" "$OUT/$n.olean" "$LANE/$n.lean" "$LANE"
done
# 2. BHS1 A5/A6 (S18-chart / Equation-level Hilbert locator)
run BHS1_Covariant "$OUT/BHS1/Covariant.olean" "BHS1/Covariant.lean" .
run BHS1_Variations "$OUT/BHS1/Variations.olean" "BHS1/Variations.lean" .
# 3. GRAVCERT modules
run GRAVCERT_Horizon "$OUT/GRAVCERT_Horizon.olean" "$HERE/GRAVCERT_Horizon.lean" "$HERE"
run GRAVCERT_Jstress "$OUT/GRAVCERT_Jstress.olean" "$HERE/GRAVCERT_Jstress.lean" "$HERE"
# master, with peak RSS measured
/usr/bin/time -l "$LEANB" -R "$HERE" -o "$OUT/GRAVCERT.olean" "$HERE/GRAVCERT.lean" > "$OUT/GRAVCERT.log" 2> "$OUT/GRAVCERT.time"
rc=$?
echo "GRAVCERT exit $rc" >> "$OUT/GRAVCERT_build.out"
[ $rc -eq 0 ] || { tail -40 "$OUT/GRAVCERT.log"; exit 1; }
RSS=$(grep -E "maximum resident set size" "$OUT/GRAVCERT.time" | awk '{print $1}')
echo "# GRAVCERT.lean peak RSS (bytes): ${RSS:-unavailable}" >> "$OUT/GRAVCERT_build.out"
echo "# GRAVCERT.lean peak RSS (bytes): ${RSS:-unavailable}"
# 4. axioms
"$LEANB" -R "$HERE" "$HERE/GRAVCERT_Axioms.lean" > "$OUT/GRAVCERT_axioms.out" 2>&1
rc=$?
echo "GRAVCERT_Axioms exit $rc" >> "$OUT/GRAVCERT_build.out"
[ $rc -eq 0 ] || { tail -40 "$OUT/GRAVCERT_axioms.out"; exit 1; }
N=$(grep -c "depends on axioms" "$OUT/GRAVCERT_axioms.out")
NS=$(grep -c "sorryAx" "$OUT/GRAVCERT_axioms.out")
NSTD=$(grep "depends on axioms" "$OUT/GRAVCERT_axioms.out" | grep -c "\[propext, Classical.choice, Quot.sound\]")
NWARN=$(grep -c -E "warning" "$OUT/GRAVCERT.log")
NERR=$(grep -c -E "error" "$OUT/GRAVCERT.log")
# prepend a machine-readable header
{ echo "$HDR"; echo "# command: lean -R <GRAVCERT> GRAVCERT_Axioms.lean -> exit $rc";
  echo "# declarations with axiom lines: $N; standard-axiom lines: $NSTD; sorryAx lines: $NS";
  echo "# errors/warnings in GRAVCERT.lean build log: $NERR / $NWARN";
  echo "# sorry/axiom/native_decide lines in GRAVCERT sources: $(grep -E '\bsorry\b|^axiom|native_decide' "$HERE"/GRAVCERT*.lean | wc -l | tr -d ' ')";
  cat "$OUT/GRAVCERT_axioms.out"; } > "$OUT/GRAVCERT_axioms_full.out"
mv "$OUT/GRAVCERT_axioms_full.out" "$OUT/GRAVCERT_axioms.out"
echo "# axiom lines $N / standard $NSTD / sorryAx $NS" >> "$OUT/GRAVCERT_build.out"

# 5. MUTATE: each master claim's negation / wrong claim must fail
{ echo "$HDR"; echo "# Each mutant must FAIL to compile (nonzero exit, error on the planted claim).";
  for i in 1 2 3 4 5 6; do
    "$LEANB" -R "$HERE" "$HERE/mutate/GRAVCERT_MUTATE_M$i.lean" > "$OUT/mutate_M$i.log" 2>&1
    rc=$?
    echo "## M$i"
    grep -E "error" "$OUT/mutate_M$i.log" | head -3
    if grep -q -E "unknown module|object file .* does not exist" "$OUT/mutate_M$i.log"; then
      echo "IMPORT PROBLEM (mutant not valid)"; fi
    if [ $rc -ne 0 ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit 0 -> COMPILED (MUTANT DID NOT BITE)"; fi
  done; } > "$OUT/GRAVCERT_mutate.out"
MUTOK=$(grep -c "FAILS AS REQUIRED" "$OUT/GRAVCERT_mutate.out")
echo "# mutants failing as required: $MUTOK/6" >> "$OUT/GRAVCERT_build.out"

# 6. K0/K1
python3 "$HERE/gravecert_k0.py" --lean "$LEANB" --leanpath "$LEAN_PATH" --root "$HERE" --repo "$REPO" --k1 \
  > "$OUT/GRAVCERT_k0.out" 2>&1
K0RC=$?
cat "$OUT/GRAVCERT_k0.out" >> "$OUT/GRAVCERT_build.out"
echo "# K0/K1 exit: $K0RC" >> "$OUT/GRAVCERT_build.out"

if [ "$MUTOK" -ne 6 ] || [ "$K0RC" -ne 0 ] || [ "$NS" -ne 0 ] || [ "$NSTD" -ne "$N" ]; then
  echo "BUILD CONTROL FAILURE" >> "$OUT/GRAVCERT_build.out"
  exit 1
fi
echo "GRAVCERT BUILD OK" | tee -a "$OUT/GRAVCERT_build.out"
