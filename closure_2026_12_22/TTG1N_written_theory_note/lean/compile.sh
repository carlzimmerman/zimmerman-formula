#!/bin/bash
# TTG1N: the Lean file must compile with no error, no sorry and standard axioms only; its altered twin (four false statements) must fail
# on exactly those four: only m1 to m4 may rest on sorryAx there.
H="$(cd "$(dirname "$0")" && pwd)"; cd "$H/../../../fable_independent_2026/lean_2026" || exit 2
nice -n 10 lake env lean "$H/TTG1N.lean" > "$H/compile.txt" 2>&1; a=$?
nice -n 10 lake env lean "$H/TTG1N_MUTATE.lean" > "$H/compile_MUTATE.txt" 2>&1; b=$?
for f in compile.txt compile_MUTATE.txt; do sed -E "s#[^ ]*/(TTG1N(_MUTATE)?\.lean)#\1#g" "$H/$f" > "$H/$f.tmp" && mv "$H/$f.tmp" "$H/$f"; done
good=$(grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]" "$H/compile.txt"); bad=$(grep -c "sorryAx" "$H/compile.txt")
false4=$(grep -cE "TTG1N\.m[1-4]' depends on axioms: .*sorryAx" "$H/compile_MUTATE.txt"); all=$(grep -c "sorryAx" "$H/compile_MUTATE.txt")
echo "TTG1N.lean exit $a (0 wanted), $good of 10 theorems on the three standard axioms, $bad on sorryAx (0 wanted)" | tee -a "$H/compile.txt"
echo "TTG1N_MUTATE.lean exit $b (not 0 wanted), $false4 of 4 altered statements unproved, $all unproved in all (4 wanted)" | tee -a "$H/compile_MUTATE.txt"
[ $a -eq 0 ] && [ $b -ne 0 ] && [ "$good" -eq 10 ] && [ "$bad" -eq 0 ] && [ "$false4" -eq 4 ] && [ "$all" -eq 4 ]
