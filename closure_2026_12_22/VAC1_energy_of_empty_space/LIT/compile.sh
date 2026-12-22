#!/bin/bash
# compiles the certificate and the altered copies with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/VAC1_energy_of_empty_space/LIT
lake env lean $D/LIT.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
lake env lean $D/LIT_TWINS_FALSE.lean > $D/compile_TWINS_FALSE.txt 2>&1; echo "exit $?" >> $D/compile_TWINS_FALSE.txt
