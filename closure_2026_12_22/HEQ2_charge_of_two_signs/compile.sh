#!/bin/bash
# HEQ2: compile HEQ2.lean, its false twin and the file that proves two of the altered statements false, from source with the repository's own Lean project (Mathlib as built there, nothing downloaded). Writes compile.txt and compile_MUTATE.txt beside this file.
H=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$H/../.." && pwd); BD=$(mktemp -d "${TMPDIR:-/tmp}/heq2_XXXXXX")
cd "$ROOT/fable_independent_2026/lean_2026" || exit 1
P=$(lake env printenv LEAN_PATH); LEAN=$(lake env which lean); export LEAN_PATH="$BD:$P" LEAN_NUM_THREADS=2
"$LEAN" -R "$H" -o "$BD/HEQ2.olean" "$H/HEQ2.lean" 2>&1 | sed -e "s#$H/##g; s#$ROOT/##g" > "$H/compile.txt"; a=${PIPESTATUS[0]}
"$LEAN" -R "$H" "$H/HEQ2_MUTATE.lean" 2>&1 | sed -e "s#$H/##g; s#$ROOT/##g" > "$H/compile_MUTATE.txt"; b=${PIPESTATUS[0]}
"$LEAN" -R "$H" "$H/HEQ2_FALSE.lean" 2>&1 | sed -e "s#$H/##g; s#$ROOT/##g" >> "$H/compile.txt"; f=${PIPESTATUS[0]}
rm -rf "$BD"; n=$(grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]" "$H/compile.txt"); t=$(grep -c "depends on axioms" "$H/compile.txt"); e=$(grep -c "error" "$H/compile_MUTATE.txt")
if [ "$a" = 0 ] && [ "$b" != 0 ] && [ "$n" = "$t" ] && [ "$n" = 14 ] && [ "$f" = 0 ] && [ "$e" = 4 ] && ! grep -q "sorry" "$H/compile.txt" "$H/compile_MUTATE.txt"; then echo "HEQ2.lean accepted, 12 theorems on Lean's three axioms, four altered statements refused, two of them proved false"; else echo "FAILED a=$a b=$b n=$n t=$t e=$e"; exit 1; fi
