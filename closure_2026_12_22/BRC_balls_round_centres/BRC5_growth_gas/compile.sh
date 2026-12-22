#!/bin/bash
# certificate (must exit 0) and the twin of altered statements (must exit 1), one after the other, pinned Mathlib; paths relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/BRC_balls_round_centres/BRC5_growth_gas
nice -n 10 lake env lean $D/BRC5.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
[ -f $D/BRC5_MUTATE.lean ] && { nice -n 10 lake env lean $D/BRC5_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt; }
