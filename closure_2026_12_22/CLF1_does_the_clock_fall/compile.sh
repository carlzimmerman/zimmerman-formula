#!/bin/bash
# compiles the certificate and its wrong twin with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_22/CLF1_does_the_clock_fall
for f in ${1:-CLF1 CLF1_MUTATE}; do ( lake env lean -j1 $D/$f.lean > $D/compile_$f.txt 2>&1; echo "exit $?" >> $D/compile_$f.txt ) & done
wait
