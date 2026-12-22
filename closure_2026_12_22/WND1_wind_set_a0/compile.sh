#!/bin/bash
# compiles the certificate and the four wrong copies with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/WND1_wind_set_a0
lake env lean $D/WND1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
lake env lean $D/WND1_TWINS_FALSE.lean > $D/compile_TWINS_FALSE.txt 2>&1; echo "exit $?" >> $D/compile_TWINS_FALSE.txt
