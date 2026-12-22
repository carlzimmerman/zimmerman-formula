#!/bin/bash
# waits for the first scoring run (its process id is argument 1), then scores the rest one after the other
export OMP_NUM_THREADS=1
while kill -0 "$1" 2>/dev/null; do sleep 5; done
nice -n 10 python3 w1_score.py geo75 geo90 past85 past70 axis75 axis1 past8585 yukm3 yukm10 yukp3 yukp10 yukp1 seqhh seqinv depm25 dep25 past7070 axis50 geo00 geo25 sq50 >> w1_score.out 2>&1
