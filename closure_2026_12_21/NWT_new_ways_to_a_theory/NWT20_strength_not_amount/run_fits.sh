#!/bin/bash
# one process at a time; needs NWT20_SCRATCH (see env.sh); writes parts/*.json
cd "$(dirname "$0")"; . ./env.sh
r() { [ -e parts/$1.json ] || nice -n 10 python3 nwt20_fit.py "$@"; }
r p1000 1.0 plain fid;      r s1000 1.0 strength p1000
r s0900 0.9 strength s1000; r s0800 0.8 strength s0900; r s0650 0.65 strength s0900+s0800; r s0500 0.5 strength s0800+s0650
r s0330 0.33 strength s0650+s0500; r s0185 0.185 strength s0500+s0330
r r1000 1.0 rescue s1000; r r0500 0.5 rescue s0500; r r0185 0.185 rescue s0185
NWT20_MUTATE=1 r m0500 0.5 strength fid; NWT20_MUTATE=1 r m0185 0.185 strength fid
r p0500 0.5 plain s0500; r p0900 0.9 plain s0900
r t0500 0.5 strength scaled; r s0950 0.95 strength s1000; r s1050 1.05 strength s1000
r r0330 0.33 rescue s0330; r x0185 0.185 rescue r0500+r0330
