#!/bin/bash
# compiles the certificate and the altered statement (proved false) with the pinned Mathlib; paths are relative to the repository; expected: exit 0 twice
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/GWP1_push_that_gives_way
nice -n 10 lake env lean $D/GWP1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
nice -n 10 lake env lean $D/GWP1_FALSE.lean > $D/compile_FALSE.txt 2>&1; echo "exit $?" >> $D/compile_FALSE.txt
