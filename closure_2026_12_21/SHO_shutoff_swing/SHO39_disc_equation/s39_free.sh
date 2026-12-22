#!/bin/bash
cd "$(dirname "$0")"
for k in 0 1 2 3; do nice -n 5 python3 -B s39_free.py $k & done; wait
for k in 4 5 6 7; do nice -n 5 python3 -B s39_free.py $k & done; wait
python3 -B s39_free.py print
