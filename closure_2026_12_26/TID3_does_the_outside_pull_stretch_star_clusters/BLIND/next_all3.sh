#!/bin/sh
# one job at a time on the chip; waits for the first queue (its process number is given)
cd "$(dirname "$0")"
while kill -0 $1 2>/dev/null; do sleep 3; done
nice -n 8 python3 -B -W ignore next_nb.py run 0 6 C,Q
nice -n 8 python3 -B -W ignore next_nb.py run 6 14 A,B,N2,C
