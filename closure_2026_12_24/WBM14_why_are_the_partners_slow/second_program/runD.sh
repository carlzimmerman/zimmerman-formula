#!/bin/bash
export OMP_NUM_THREADS=1
for r in main middle close mg4 "doubles in"; do for f in canonical alt; do for l in N R U; do echo "$r|$f|$l"; done; done; done | xargs -P 4 -I{} bash -c 'IFS="|" read r f l <<< "{}"; nice -n 10 python3 -B skiesD.py "$r" $f $l' > skiesD.out 2>&1
