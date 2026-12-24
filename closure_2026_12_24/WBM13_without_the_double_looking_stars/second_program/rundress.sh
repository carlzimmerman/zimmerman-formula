#!/bin/bash
# skies with hidden stars; three at a time; more and fewer wait for their stores
export OMP_NUM_THREADS=1
(for c in main blind; do nice -n 10 python3 -B dress.py $c N; done) > d1.tmp 2>&1 &
(for c in main blind; do nice -n 10 python3 -B dress.py $c R; nice -n 10 python3 -B dress.py $c U; done) > d2.tmp 2>&1 &
wait
while [ ! -f hidden.out ]; do sleep 5; done
(for c in more fewer; do nice -n 10 python3 -B dress.py $c N; done) > d3.tmp 2>&1 &
(for c in more fewer; do nice -n 10 python3 -B dress.py $c R; nice -n 10 python3 -B dress.py $c U; done) > d4.tmp 2>&1 &
wait
cat d?.tmp > dress.out; rm d?.tmp
