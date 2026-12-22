#!/bin/bash
# certificate (must exit 0) and the twin of altered statements (must exit 1), one after the other, pinned Mathlib; paths relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT9_baryon_only_action
nice -n 10 lake env lean $D/NWT9.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
[ -f $D/NWT9_MUTATE.lean ] && { nice -n 10 lake env lean $D/NWT9_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt; }
