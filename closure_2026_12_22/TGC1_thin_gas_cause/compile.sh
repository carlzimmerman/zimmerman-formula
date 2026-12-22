#!/bin/bash
# compiles the certificate and its wrong twins side by side with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/TGC1_thin_gas_cause
( lake env lean $D/TGC1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt ) &
( lake env lean $D/TGC1_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt ) &
wait
