#!/bin/bash
# compiles the certificate and the altered statements (proved false) with the pinned Mathlib; paths are relative to the repository; expected: exit 0 twice
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/TCL1_threshold_clock_in_clusters
nice -n 10 lake env lean $D/TCL1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
nice -n 10 lake env lean $D/TCL1_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt
