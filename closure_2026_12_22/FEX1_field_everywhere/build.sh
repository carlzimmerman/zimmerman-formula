#!/bin/bash
# FEX1 to FEX4: compile the whole chain again from source into an empty folder. Writes compile.txt, compile_twins.txt, compile_MUTATE.txt beside this file.
# The modules DRV1, ELV1 and SOB1 of the repository's Lean project and Mathlib are taken as built there (the reviewers compiled the five that are used from source too). Nothing is downloaded.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); G=$ROOT/astra_63_push/gravity; BD=$(mktemp -d "${TMPDIR:-/tmp}/fex1_XXXXXX"); mkdir "$BD/S2b" "$BD/log"
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
one() { local src="$1/$2.lean" n; n=$(basename "$2"); "$LEAN" -R "$1" -o "$BD/$2.olean" "$src" > "$BD/log/$n.raw" 2>&1; echo "$n.lean exit $?" >> "$BD/log/$n.raw"; sed -e "s#$ROOT/##g" "$BD/log/$n.raw" > "$BD/log/$n"; }
together() { local r="$1" m; shift; for m in "$@"; do one "$r" "$m" & done; wait; }   # modules that do not need each other
collect() { local out="$1" m; shift; : > "$H/$out"; for m in "$@"; do cat "$BD/log/$m" >> "$H/$out"; done; }
GRAV="Gap Modular Domain Source Trial Minimum WeakTest LocalL2 Gradients WholeSpace"
one "$G" S2b/FormB; for m in $GRAV; do one "$G" $m; done
one "$H" FEX1_Statement; one "$H" FEX2_Statement
together "$H" FEX1_A1 FEX1_A23 FEX1_B; together "$H" FEX2_P FEX2_M FEX2_U; together "$H" FEX1_Main FEX1_twins FEX2_twins
together "$H" FEX1_Tied FEX2_Main FEX3_Statement; together "$H" FEX2_Physical FEX3_U FEX4_Statement; together "$H" FEX4_Smooth FEX_Review; one "$H" FEX4_Round; one "$H" FEX1_MUTATE
collect compile.txt FormB $GRAV FEX1_Statement FEX1_A1 FEX1_A23 FEX1_B FEX1_Main FEX1_Tied FEX2_Statement FEX2_P FEX2_M FEX2_U FEX2_Main FEX2_Physical FEX3_Statement FEX3_U FEX4_Statement FEX4_Smooth FEX4_Round FEX_Review
collect compile_twins.txt FEX1_twins FEX2_twins; collect compile_MUTATE.txt FEX1_MUTATE; rm -rf "$BD"
bad=$(cat "$H/compile.txt" "$H/compile_twins.txt" | grep "\.lean exit" | grep -vc "exit 0"); n=$(cat "$H/compile.txt" "$H/compile_twins.txt" | grep -c "exit 0")
m=$(grep -c "error: Type mismatch" "$H/compile_MUTATE.txt"); e=$(grep -c "error" "$H/compile_MUTATE.txt")   # every altered statement refused, and for no other reason
if grep -q "sorryAx" "$H/compile.txt" "$H/compile_twins.txt"; then echo "sorry found"; exit 1; fi
if [ "$bad" = 0 ] && [ "$n" = 31 ] && [ "$m" = 4 ] && [ "$e" = 4 ]; then echo "all $n files accepted, all four altered statements refused"; else echo "FAILED bad=$bad n=$n m=$m e=$e"; exit 1; fi
