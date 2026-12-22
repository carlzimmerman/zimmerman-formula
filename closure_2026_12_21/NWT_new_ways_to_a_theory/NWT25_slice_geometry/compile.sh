#!/bin/bash
# compiles the certificate, then the wrong twin (one job at a time), with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT25_slice_geometry
export LEAN_NUM_THREADS=1
nice -n 10 lake env lean $D/NWT25.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
[ -f $D/NWT25_MUTATE.lean ] && { nice -n 10 lake env lean $D/NWT25_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt; }
