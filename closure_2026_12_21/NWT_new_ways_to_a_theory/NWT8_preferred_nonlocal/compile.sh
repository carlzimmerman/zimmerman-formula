#!/bin/bash
# compiles the certificate, then the wrong twin (one after the other), with the pinned Mathlib; paths are relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT8_preferred_nonlocal
nice -n 10 lake env lean $D/NWT8.lean > $D/compile.txt 2>&1; echo "exit $?" >> $D/compile.txt
nice -n 10 lake env lean $D/NWT8_MUTATE.lean > $D/compile_MUTATE.txt 2>&1; echo "exit $?" >> $D/compile_MUTATE.txt
