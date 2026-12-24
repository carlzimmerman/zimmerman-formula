#!/bin/bash
# Compiles LCC1, LCC2 and LCC3 from source into a new empty folder and judges them. Usage: ./build.sh [folder with the Lean packages]
# Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
cd "$(dirname "$0")" || exit 2
D=$PWD; A=$(cd ../LCC1_calm_charge_in_lean && pwd) || exit 2; B=$(cd ../LCC2_from_the_relativistic_action && pwd) || exit 2; K=$(cd "${1:-../../fable_independent_2026/lean_2026}" && pwd) || exit 2
O=$(mktemp -d); LP=$O
for p in "$K"/.lake/packages/*/.lake/build/lib/lean; do LP=$LP:$p; done
LEAN=$(cd "$K" && elan which lean)
one() { d=$D; case $1 in LCC1_*) d=$A;; LCC2_*) d=$B;; esac; LEAN_PATH=$LP LEAN_NUM_THREADS=2 "$LEAN" -R "$d" -o "$O/$1.olean" "$d/$1.lean" > "$O/$1.txt" 2>&1; echo $? > "$O/$1.code"; }
many() { for f in "$@"; do one "$f" & done; wait; }
many LCC1_Statement
many LCC1_Hilbert LCC1_Push LCC2_Statement
many LCC1_Meet LCC1_Tools LCC1_Box LCC2_Metric LCC3_Statement
many LCC1_Action LCC1_Round LCC1_Slice LCC2_Curvature LCC2_Flat LCC2_Stream
many LCC1_Body LCC2_Near LCC2_Weak LCC3_Tools
many LCC1_False LCC2_Limit LCC3_Link LCC3_Even LCC3_Size LCC3_Bit
many LCC2_Run LCC2_Extra LCC3_Vary LCC3_Others
many LCC2_False LCC3_Gravity
many LCC2_Main LCC2_MUTATE LCC3_Expand
many LCC3_False
many LCC3_Main LCC3_MUTATE
ok=1; n=0
for f in LCC1_{Statement,Hilbert,Push,Meet,Tools,Box,Action,Round,Slice,Body,False} LCC2_{Statement,Metric,Stream,Curvature,Flat,Near,Weak,Limit,Run,Extra,False,Main} LCC3_{Statement,Tools,Link,Even,Size,Bit,Vary,Others,Gravity,Expand,False,Main}; do
  c=$(cat "$O/$f.code"); s=$(grep -c "sorry" "$O/$f.txt"); n=$((n+1))
  echo "$f: exit $c, lines with sorry $s"; [ "$c" = 0 ] && [ "$s" = 0 ] || ok=0
done
judge() { # lane, theorems wanted, wrong proofs wanted
  good=$(grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]$" "$O/$1_Main.txt"); all=$(grep -c "axioms" "$O/$1_Main.txt")
  echo "$1: theorems printed $all, on the three standard axioms alone $good"; [ "$all" = "$2" ] && [ "$good" = "$2" ] || ok=0
  bad=$(grep -c "error: Type mismatch" "$O/$1_MUTATE.txt"); hole=$(grep -c "sorryAx" "$O/$1_MUTATE.txt")
  echo "$1: wrong proofs refused $bad of $3, hole seen $hole of 1"; [ "$bad" = "$3" ] && [ "$hole" = 1 ] && [ "$(cat "$O/$1_MUTATE.code")" != 0 ] || ok=0
}
judge LCC2 17 6
judge LCC3 14 6
grep "axioms" "$O/LCC3_Main.txt"
[ $ok = 1 ] && echo "ACCEPTED: $n files" || { echo "REJECTED"; exit 1; }
