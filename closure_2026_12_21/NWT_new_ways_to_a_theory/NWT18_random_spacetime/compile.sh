#!/bin/bash
# compiles the certificate, then the wrong twins (must fail), one after the other, with the pinned Mathlib
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT18_random_spacetime
for f in NWT18 NWT18_TWIN; do nice -n 10 lake env lean -j1 $D/$f.lean > $D/compile_$f.txt 2>&1; echo "exit $?" >> $D/compile_$f.txt; done
