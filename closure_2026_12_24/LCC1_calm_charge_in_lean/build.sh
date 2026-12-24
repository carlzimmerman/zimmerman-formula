#!/bin/bash
# Compiles everything from source into a new empty folder and judges it. Usage: ./build.sh [folder with the Lean packages]
# Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
cd "$(dirname "$0")" || exit 2
D=$PWD; K=$(cd "${1:-../../fable_independent_2026/lean_2026}" && pwd) || exit 2
O=$(mktemp -d); LP=$O
for p in "$K"/.lake/packages/*/.lake/build/lib/lean; do LP=$LP:$p; done
LEAN=$(cd "$K" && elan which lean)
one() { LEAN_PATH=$LP LEAN_NUM_THREADS=4 "$LEAN" -R "$D" -o "$O/$1.olean" "$D/$1.lean" > "$O/$1.txt" 2>&1; echo $? > "$O/$1.code"; }
one LCC1_Statement
one LCC1_Hilbert & one LCC1_Push & wait
one LCC1_Meet & one LCC1_Tools & one LCC1_Box & wait
one LCC1_Action & one LCC1_Round & one LCC1_Slice & wait
one LCC1_Body
one LCC1_False
one LCC1_Main & one LCC1_MUTATE & wait
ok=1; n=0
for f in Statement Hilbert Push Meet Tools Box Action Round Slice Body False Main; do
  c=$(cat "$O/LCC1_$f.code"); s=$(grep -c "sorry" "$O/LCC1_$f.txt"); n=$((n+1))
  echo "LCC1_$f: exit $c, lines with sorry $s"; [ "$c" = 0 ] && [ "$s" = 0 ] || ok=0
done
good=$(grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]$" "$O/LCC1_Main.txt"); all=$(grep -c "axioms" "$O/LCC1_Main.txt")
echo "theorems printed $all, on the three standard axioms alone $good"; [ "$all" = 19 ] && [ "$good" = 19 ] || ok=0
bad=$(grep -c "error: Type mismatch" "$O/LCC1_MUTATE.txt"); hole=$(grep -c "sorryAx" "$O/LCC1_MUTATE.txt")
echo "wrong proofs refused $bad of 6, hole seen $hole of 1"; [ "$bad" = 6 ] && [ "$hole" = 1 ] && [ "$(cat "$O/LCC1_MUTATE.code")" != 0 ] || ok=0
grep "axioms" "$O/LCC1_Main.txt"
[ $ok = 1 ] && echo "ACCEPTED: $n files" || { echo "REJECTED"; exit 1; }
