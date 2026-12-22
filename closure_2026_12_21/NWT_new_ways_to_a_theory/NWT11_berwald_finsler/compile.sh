#!/bin/bash
# compiles the certificate and its wrong twin with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT11_berwald_finsler
lake env lean $D/NWT11.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
lake env lean $D/NWT11_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt
