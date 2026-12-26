#!/bin/bash
# made-up skies with known answers; at most three at a time
cd "$(dirname "$0")"
( for f in can alt; do for k in 0 50 100; do echo "$f main 50 $k"; done; for c in round long none f40 slow k27 steep flat scale; do echo "$f $c 50 0"; done; done ) | xargs -P 3 -L 1 nice -n 8 python3 -B wbm19_known.py
