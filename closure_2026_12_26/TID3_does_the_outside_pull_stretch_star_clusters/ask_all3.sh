#!/bin/bash
# TID3: the shapes asked by MOND's uneven pull, for every real cluster; four processes
cd "$(dirname "$0")"
for t in ${*:-cb cr ab qb}; do for w in 0 1 2 3; do echo $t $w 4; done; done | xargs -P 4 -L 1 nice -n 6 python3 -B -W ignore tid3_ask.py
