#!/bin/bash
# compiles the certificate and the twin that must fail, one after the other; paths are relative to the repository
cd "$(dirname "$0")/../../../fable_independent_2026/lean_2026" || exit 9
D=../../closure_2026_12_21/NWT_new_ways_to_a_theory/NWT10_active_medium
for p in ":" "_MUTATE:_MUTATE"; do
  f=${p%%:*}
  nice -n 10 lake env lean $D/NWT10$f.lean > $D/compile$f.txt 2>&1; echo "exit $?" >> $D/compile$f.txt
done
