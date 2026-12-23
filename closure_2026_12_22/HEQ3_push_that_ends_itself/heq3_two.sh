#!/bin/bash
# HEQ3 Q3: all runs of the two-halo program, three at a time; writes heq3_two.out. About 15 minutes on a busy machine.
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=1
T=$(mktemp -d "${TMPDIR:-/tmp}/heq3_XXXXXX")
F=0.8,0.9,1.0,1.03,1.06,1.09,1.12,1.15,1.2
python3 -B heq3_two.py 1 0.4 $F > "$T/a" 2>&1 &
python3 -B heq3_two.py 1 0.2 $F > "$T/b" 2>&1 &
python3 -B heq3_two.py 10 0.2 $F > "$T/c" 2>&1 &
wait
python3 -B heq3_two.py 1 0.1 1.0,1.04,1.07,1.09,1.11,1.13 > "$T/d" 2>&1 &
python3 -B heq3_two.py 10 0.1 1.0,1.04,1.07,1.09,1.11,1.13 > "$T/e" 2>&1 &
python3 -B heq3_two.py 1 0.2 0.9,1.0,1.03,1.06,1.09,1.12,1.15 0.01 > "$T/f" 2>&1 &
wait
{ echo "HEQ3 Q3. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED. Runs: equal halos on nets 0.4, 0.2; mass ratio 10 on net 0.2; equal and ratio 10 on net 0.1; equal, cost 0.01, net 0.2"
  for x in a b c d e f; do echo; cat "$T/$x"; done; } > heq3_two.out
rm -rf "$T"
grep -c "|" heq3_two.out
