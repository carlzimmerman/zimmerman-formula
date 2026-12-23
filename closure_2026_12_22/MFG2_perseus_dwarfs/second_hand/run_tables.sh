#!/bin/bash
# MFG2 second hand: all tables, one program at a time, at most four threads
cd "$(dirname "$0")"
for v in base f067 f150 mhalf m2 circ cut; do for f in canonical alt; do [ -f cache/tab_${f}_$v.npz ] || python3 predict2.py $f $v $([ $v = base ] && echo second) >> cache/log_tables.txt 2>&1; done; done
