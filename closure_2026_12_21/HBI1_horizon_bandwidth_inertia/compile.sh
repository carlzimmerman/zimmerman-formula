#!/bin/bash
# compiles the certificate, the wrong twins and the proof that every twin is false (three jobs side by side), with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/HBI1_horizon_bandwidth_inertia
( lake env lean $D/HBI1.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt ) &
( lake env lean $D/HBI1_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt ) &
( lake env lean $D/HBI1_TWINS_FALSE.lean > $D/compile_TWINS_FALSE.txt 2>&1; echo "exit $?" >> $D/compile_TWINS_FALSE.txt ) &
wait
