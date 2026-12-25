#!/bin/bash
# hidden stars and skies for the close lists, three at a time
export OMP_NUM_THREADS=1
for l in cU cR cN; do (nice -n 10 python3 -B hidden_close.py $l C SQ && nice -n 10 python3 -B dress_close.py main $l) > cl_$l.tmp 2>&1 & done
wait; cat cl_*.tmp > close.out; rm cl_*.tmp
