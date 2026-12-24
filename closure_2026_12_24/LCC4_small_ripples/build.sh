#!/bin/bash
# Compiles LCC1 to LCC4 from source into a new empty folder and judges them. Usage: ./build.sh [folder with the Lean packages] [files at a time, 4]
# Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
cd "$(dirname "$0")" || exit 2
D=$PWD; A=$(cd ../LCC1_calm_charge_in_lean && pwd) || exit 2; B=$(cd ../LCC2_from_the_relativistic_action && pwd) || exit 2; C=$(cd ../LCC3_expanding_universe && pwd) || exit 2
K=$(cd "${1:-../../fable_independent_2026/lean_2026}" && pwd) || exit 2; J=${2:-4}
O=$(mktemp -d); LP=$O
for p in "$K"/.lake/packages/*/.lake/build/lib/lean; do LP=$LP:$p; done
LEAN=$(cd "$K" && elan which lean)
one() { d=$D; case $1 in LCC1_*) d=$A;; LCC2_*) d=$B;; LCC3_*) d=$C;; esac; LEAN_PATH=$LP LEAN_NUM_THREADS=2 "$LEAN" -R "$d" -o "$O/$1.olean" "$d/$1.lean" > "$O/$1.txt" 2>&1; echo $? > "$O/$1.code"; }
many() { i=0; for f in "$@"; do one "$f" & i=$((i+1)); [ $((i % J)) = 0 ] && wait; done; wait; }
many LCC1_Statement LCC1_Hilbert
many LCC1_Push LCC1_Meet LCC2_Statement
many LCC1_Tools LCC1_Box LCC2_Metric LCC3_Statement LCC2_Stream
many LCC1_Action LCC1_Round LCC1_Slice LCC4_Statement LCC2_Curvature LCC2_Flat
many LCC1_Body LCC2_Near LCC2_Weak LCC3_Tools
many LCC3_Size LCC4_Jet LCC3_Bit LCC3_Even LCC3_Link LCC1_False LCC2_Limit
many LCC4_Growth LCC3_Vary LCC3_Others LCC2_Run LCC2_Extra
many LCC4_Metric LCC3_Gravity LCC4_Text LCC2_False
many LCC4_Rip LCC3_Expand LCC2_Main LCC2_MUTATE
many LCC4_Lag LCC4_Nudge LCC4_Theta LCC3_False
many LCC4_Grav LCC4_Weak LCC3_Main LCC3_MUTATE
many LCC4_Soft LCC4_Cos
many LCC4_Total LCC4_Tone
many LCC4_Fields
many LCC4_Ten
many LCC4_Sm
many LCC4_All LCC4_Due LCC4_Due0 LCC4_DueS
many LCC4_Space
many LCC4_R1
many LCC4_R2
many LCC4_Ode LCC4_Sing
many LCC4_R3
many LCC4_False
many LCC4_Main LCC4_MUTATE
ok=1; n=0
for f in LCC1_{Statement,Hilbert,Push,Meet,Tools,Box,Action,Round,Slice,Body,False} LCC2_{Statement,Metric,Stream,Curvature,Flat,Near,Weak,Limit,Run,Extra,False,Main} LCC3_{Statement,Tools,Link,Even,Size,Bit,Vary,Others,Gravity,Expand,False,Main} \
  LCC4_{Statement,Jet,Growth,Text,Metric,Rip,Lag,Theta,Grav,Nudge,Soft,Weak,Total,Fields,Ten,Sm,All,Due0,Due,DueS,Space,R1,Cos,Tone,R2,Ode,Sing,R3,False,Main}; do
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
judge LCC4 13 6
grep "axioms" "$O/LCC4_Main.txt"
[ $ok = 1 ] && echo "ACCEPTED: $n files" || { echo "REJECTED"; exit 1; }
