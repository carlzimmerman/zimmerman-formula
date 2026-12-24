#!/bin/bash
# all stores of made-up pairs not yet on disk, then the checks: one process at a time
export OMP_NUM_THREADS=1
cd "$(dirname "$0")"
D=../../_external_data/wbm4
while pgrep -f "wbm4_engine.py lib" > /dev/null; do sleep 2; done
L() { [ -f "$D/lib_$1_$2.npz" ] || nice -n 10 python3 -B wbm4_engine.py lib "$1" "$2" 0 "$3" 1; }
for s in U R; do L N $s 96; done
for s in cU cR F; do L N $s 40; done
for f in canonical alt; do for s in U R; do L B$f $s 96; done; done
for v in IN Icanonical Ialt; do for s in U R; do L $v $s 96; done; for s in cU cR; do L $v $s 24; done; done
for v in h0 h373 slow n12 n15 nofast noplx; do for s in U R; do L $v $s 32; done; done
for v in h0 h373 slow n12; do for s in cU cR; do L $v $s 24; done; done
echo ALL STORES DONE
