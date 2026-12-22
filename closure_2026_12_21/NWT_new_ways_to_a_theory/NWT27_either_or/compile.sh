#!/bin/bash
# compiles the certificate and its twin (which must fail), one after the other, with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT27_either_or
nice -n 10 lake env lean $D/NWT27.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
nice -n 10 lake env lean $D/NWT27_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt
