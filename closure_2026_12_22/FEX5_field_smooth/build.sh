#!/bin/bash
# FEX5: compile the whole chain again from source into an empty folder (the FEX1, FEX2, FEX4 files it stands on included). Writes compile.txt and compile_MUTATE.txt beside this file.
# The modules DRV1, ELV1 and SOB1 of the repository's Lean project and Mathlib are taken as built there. Nothing is downloaded. At most three compilers run at once.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); G=$ROOT/astra_63_push/gravity; F=$ROOT/closure_2026_12_22/FEX1_field_everywhere
BD=$(mktemp -d "${TMPDIR:-/tmp}/fex5_XXXXXX"); mkdir "$BD/S2b" "$BD/log"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
one() { local src="$1/$2.lean" n; n=$(basename "$2"); "$LEAN" -R "$1" -o "$BD/$2.olean" "$src" > "$BD/log/$n.raw" 2>&1; echo "$n.lean exit $?" >> "$BD/log/$n.raw"; sed -e "s#$ROOT/##g" "$BD/log/$n.raw" > "$BD/log/$n"; }
together() { local r="$1" m; shift; for m in "$@"; do one "$r" "$m" & done; wait; }   # modules that do not need each other
GRAV="Gap Modular Domain Source Trial Minimum WeakTest LocalL2 Gradients WholeSpace"
one "$G" S2b/FormB; for m in $GRAV; do one "$G" $m; done
one "$F" FEX1_Statement; one "$F" FEX2_Statement; one "$F" FEX4_Statement; one "$H" FEX5_Statement
together "$F" FEX1_A1 FEX1_A23 FEX1_B; together "$F" FEX2_P FEX2_M FEX2_U
one "$F" FEX1_Main; one "$F" FEX2_Main; together "$F" FEX2_Physical FEX4_Smooth
MINE1="FEX5_S FEX5_F FEX5_R"; MINE2="FEX5_C FEX5_L2 FEX5_L4"; MINE3="FEX5_Join FEX5_twins FEX5_Sharp"
together "$H" $MINE1; together "$H" $MINE2; together "$H" $MINE3; one "$H" FEX5_L3; one "$H" FEX5_Main; one "$H" FEX5_MUTATE
ALL="FormB $GRAV FEX1_Statement FEX2_Statement FEX4_Statement FEX1_A1 FEX1_A23 FEX1_B FEX1_Main FEX2_P FEX2_M FEX2_U FEX2_Main FEX2_Physical FEX4_Smooth FEX5_Statement $MINE1 $MINE2 FEX5_L3 $MINE3 FEX5_Main"
: > "$H/compile.txt"; for m in $ALL; do cat "$BD/log/$m" >> "$H/compile.txt"; done; cat "$BD/log/FEX5_MUTATE" > "$H/compile_MUTATE.txt"; rm -rf "$BD"
want=$(echo $ALL | wc -w | tr -d ' '); n=$(grep -c "\.lean exit 0" "$H/compile.txt"); m=$(grep -c "error: Type mismatch" "$H/compile_MUTATE.txt"); e=$(grep -c "error" "$H/compile_MUTATE.txt")
odd=$(grep "depends on axioms" "$H/compile.txt" | grep -vc "\[propext, Classical.choice, Quot.sound\]")
if grep -q "sorry" "$H/compile.txt"; then echo "sorry found"; exit 1; fi
if [ "$n" = "$want" ] && [ "$m" = 4 ] && [ "$e" = 4 ] && [ "$odd" = 0 ]; then echo "all $n files accepted, all four altered statements refused, no axiom beyond Lean's three"; else echo "FAILED n=$n of $want m=$m e=$e odd=$odd"; exit 1; fi
