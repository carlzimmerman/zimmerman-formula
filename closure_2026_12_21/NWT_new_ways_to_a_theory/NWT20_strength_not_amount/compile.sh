#!/bin/bash
# compiles the certificate (must exit 0) and the wrong twin (must exit 1), one after the other, with the pinned Mathlib
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT20_strength_not_amount
for n in NWT20 NWT20_MUTATE; do nice -n 10 lake env lean $D/$n.lean > $D/${n}_lean.out 2>&1; echo "exit $?" >> $D/${n}_lean.out; done
