#!/bin/bash
# certificate (must exit 0) and the twin of altered statements (must exit 1), pinned Mathlib; paths relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/PKW_peaked_windows/PKW3_outside_pulls
nice -n 10 lake env lean $D/PKW3.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
nice -n 10 lake env lean $D/PKW3_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt
