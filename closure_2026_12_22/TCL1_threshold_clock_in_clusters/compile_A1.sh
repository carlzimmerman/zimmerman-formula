#!/bin/bash
# as compile.sh, for addendum A1; expected: exit 0 twice
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/TCL1_threshold_clock_in_clusters
nice -n 10 lake env lean $D/TCL1_A1.lean > $D/compile_A1.txt 2>&1; echo "exit $?" >> $D/compile_A1.txt
nice -n 10 lake env lean $D/TCL1_A1_MUTATE.lean > $D/compile_A1_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_A1_MUTATE.txt
