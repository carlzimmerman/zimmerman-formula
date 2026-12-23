#!/bin/bash
# ACW1: the Lean file must compile with no error, no sorry and standard axioms only; its altered twin (one false statement) must fail on it.
H="$(cd "$(dirname "$0")" && pwd)"; cd "$H/../../../fable_independent_2026/lean_2026" || exit 2
nice -n 5 lake env lean "$H/ACW1.lean" > "$H/compile.txt" 2>&1; a=$?
nice -n 5 lake env lean "$H/ACW1_MUTATE.lean" > "$H/compile_MUTATE.txt" 2>&1; b=$?
for f in compile.txt compile_MUTATE.txt; do sed -E "s#[^ ]*/(ACW1(_MUTATE)?\.lean)#\1#g" "$H/$f" > "$H/$f.tmp" && mv "$H/$f.tmp" "$H/$f"; done
good=$(grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]" "$H/compile.txt"); bad=$(grep -c sorryAx "$H/compile.txt"); f1=$(grep -c "ACW1.m1' depends on axioms: .*sorryAx" "$H/compile_MUTATE.txt"); ok1=$(grep -c "ACW1.m1_false' depends on axioms: \[propext, Classical.choice, Quot.sound\]" "$H/compile_MUTATE.txt")
echo "ACW1.lean exit $a (0 wanted), $good of 5 theorems on the three standard axioms, $bad on sorryAx" | tee -a "$H/compile.txt"; echo "ACW1_MUTATE.lean exit $b (not 0 wanted), false statement unproved $f1, proved false $ok1" | tee -a "$H/compile_MUTATE.txt"
[ $a -eq 0 ] && [ $b -ne 0 ] && [ "$good" -eq 5 ] && [ "$bad" -eq 0 ] && [ "$f1" -eq 1 ] && [ "$ok1" -eq 1 ]
