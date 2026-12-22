#!/bin/bash
# reruns every number of this folder (after: python3 r1_field.py mass; python3 r1_field.py field ABX)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
f(){ n=$1; shift; echo "$n $*"; }
{ f B B; f A A; f AB AB; f X X; f B_n2 B noise=second; f A_n2 A noise=second; f AB_n2 AB noise=second; f X_n2 X noise=second; f B_ownT B T=own; f AB_ownT AB T=own; f B_ring B ring=1; f B_plus B plus=1; f A_plus A plus=1; f AB_plus AB plus=1; f B_q7 B q=0.7; f B_plus_q7 B plus=1 q=0.7; f AB_plus_q7 AB plus=1 q=0.7; f B_lin B lin=1; f A_lin A lin=1; f X_lin X lin=1; f B_lin_n2 B lin=1 noise=second; f B_lin_plus_q7 B lin=1 plus=1 q=0.7; f AB_lin_plus_q7 AB lin=1 plus=1 q=0.7; } | \
 xargs -P 3 -L 1 sh -c 'n=$0; nice -n 10 python3 r1_fit.py "$@" > r1_$n.out 2> parts_r1_$n.err || echo FAIL $n; [ -s parts_r1_$n.err ] || rm -f parts_r1_$n.err'
