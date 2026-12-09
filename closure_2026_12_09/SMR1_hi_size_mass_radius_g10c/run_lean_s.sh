#!/bin/sh
# Compile SMR1_S.lean (expect exit 0) and SMR1_S_MUTATE.lean (expect exit 1) in the repo's Lean project.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 2
lake env lean "$HERE/SMR1_S.lean" > "$HERE/SMR1_S_lean.out" 2>&1; MAIN=$?
lake env lean "$HERE/SMR1_S_MUTATE.lean" > "$HERE/SMR1_S_MUTATE_lean.out" 2>&1; MUT=$?
echo "main exit=$MAIN mutant exit=$MUT"
grep 'depends on axioms' "$HERE/SMR1_S_lean.out" | grep -v '\[propext, Classical.choice, Quot.sound\]' | grep -v '\[propext, Quot.sound\]'
grep -c sorry "$HERE/SMR1_S.lean"
[ "$MAIN" -eq 0 ] && [ "$MUT" -eq 1 ] && echo "PASS: main 0, mutant 1"
