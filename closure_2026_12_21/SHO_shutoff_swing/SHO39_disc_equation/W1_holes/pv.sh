#!/bin/bash
export OMP_NUM_THREADS=1
P=$(pgrep -f "w1_capscore.py 300000")
kill -STOP $P
nice -n 10 python3 w1_capview.py geo50 300000 >> w1_capview.out 2>&1
nice -n 10 python3 w1_capview.py mix:geo67:2 1e12 300000 >> w1_capview.out 2>&1
nice -n 10 python3 w1_capview.py mix:geo50:2 1e12 300000 >> w1_capview.out 2>&1
kill -CONT $P
