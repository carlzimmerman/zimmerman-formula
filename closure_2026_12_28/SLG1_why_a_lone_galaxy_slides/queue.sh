#!/bin/bash
# part M: the runs that vote first, then the rows, then those beside; three at a time, two threads each, low priority. A run that is there is skipped
cd "$(dirname "$0")"; L=../../_external_data/slg1/logs; export NT=2
{ for N in 80000 320000; do for s in canonical alt5; do for p in S Q; do for z in 1 -1; do echo "$s $p $N $z"; done; done; done; done
  for s in alt5 canonical; do for p in S Q; do echo "$s $p 80000 1 seed=2"; echo "$s $p 80000 1 tag='_off3' off=3."; echo "$s $p 80000 1 tag='_l8' L=8"; echo "$s $p 80000 1 tag='_half' dt=.00025"; echo "$s $p 80000 1 tag='_long' T=10."; done; done
  for s in alt5 canonical; do echo "$s S 20000 1"; echo "$s S 20000 -1"; echo "$s A 80000 1"; echo "$s A 80000 -1"; done; } | tr -d "'" | xargs -P 3 -L 1 ./run1.sh
echo "queue M done $(date)" >> $L/queueM.log
