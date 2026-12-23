#!/bin/bash
# compiles the certificate and the altered copies with the pinned Mathlib; paths are relative to the repository
# expected: exit 0 for OFC1.lean, exit 1 (three refusals) for OFC1_TWINS_FALSE.lean
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/OFC1_clock_in_clusters
nice -n 10 lake env lean $D/OFC1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
nice -n 10 lake env lean $D/OFC1_TWINS_FALSE.lean > $D/compile_TWINS_FALSE.txt 2>&1; echo "exit $?" >> $D/compile_TWINS_FALSE.txt
