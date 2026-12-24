#!/bin/bash
# Compiles LCC1 and LCC2 from source into a new empty folder and judges them. Usage: ./build.sh [folder with the Lean packages]
# Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
cd "$(dirname "$0")" || exit 2
D=$PWD; A=$(cd ../LCC1_calm_charge_in_lean && pwd) || exit 2; K=$(cd "${1:-../../fable_independent_2026/lean_2026}" && pwd) || exit 2
O=$(mktemp -d); LP=$O
for p in "$K"/.lake/packages/*/.lake/build/lib/lean; do LP=$LP:$p; done
LEAN=$(cd "$K" && elan which lean)
one() { d=$D; case $1 in LCC1_*) d=$A;; esac; LEAN_PATH=$LP LEAN_NUM_THREADS=4 "$LEAN" -R "$d" -o "$O/$1.olean" "$d/$1.lean" > "$O/$1.txt" 2>&1; echo $? > "$O/$1.code"; }
one LCC1_Statement
one LCC1_Hilbert & one LCC1_Push & one LCC2_Statement & wait
one LCC1_Meet & one LCC1_Tools & one LCC1_Box & one LCC2_Metric & one LCC2_Stream & wait
one LCC1_Action & one LCC1_Round & one LCC1_Slice & one LCC2_Curvature & one LCC2_Flat & wait
one LCC1_Body & one LCC2_Near & one LCC2_Weak & wait
one LCC1_False & one LCC2_Limit & wait
one LCC2_Run & one LCC2_Extra & wait
one LCC2_False
one LCC2_Main & one LCC2_MUTATE & wait
ok=1; n=0
for f in LCC1_{Statement,Hilbert,Push,Meet,Tools,Box,Action,Round,Slice,Body,False} LCC2_{Statement,Metric,Stream,Curvature,Flat,Near,Weak,Limit,Run,Extra,False,Main}; do
  c=$(cat "$O/$f.code"); s=$(grep -c "sorry" "$O/$f.txt"); n=$((n+1))
  echo "$f: exit $c, lines with sorry $s"; [ "$c" = 0 ] && [ "$s" = 0 ] || ok=0
done
good=$(grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]$" "$O/LCC2_Main.txt"); all=$(grep -c "axioms" "$O/LCC2_Main.txt")
echo "theorems printed $all, on the three standard axioms alone $good"; [ "$all" = 17 ] && [ "$good" = 17 ] || ok=0
bad=$(grep -c "error: Type mismatch" "$O/LCC2_MUTATE.txt"); hole=$(grep -c "sorryAx" "$O/LCC2_MUTATE.txt")
echo "wrong proofs refused $bad of 6, hole seen $hole of 1"; [ "$bad" = 6 ] && [ "$hole" = 1 ] && [ "$(cat "$O/LCC2_MUTATE.code")" != 0 ] || ok=0
grep "axioms" "$O/LCC2_Main.txt"
[ $ok = 1 ] && echo "ACCEPTED: $n files" || { echo "REJECTED"; exit 1; }
