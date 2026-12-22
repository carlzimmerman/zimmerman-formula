#!/bin/bash
# compiles the certificate and its wrong twin with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/SHO_shutoff_swing/SHO39_disc_equation/E1_more_potentials
lake env lean $D/SHO39_E1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
[ "$1" = one ] || { lake env lean $D/SHO39_E1_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt; }
