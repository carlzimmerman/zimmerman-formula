#!/bin/bash
# compiles the certificate and its wrong twin (the twin must fail)
cd "$(dirname "$0")/../../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/SHO_shutoff_swing/SHO39_disc_equation/R6_equation
lake env lean $D/SHO39_R6.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
lake env lean $D/SHO39_R6_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt
