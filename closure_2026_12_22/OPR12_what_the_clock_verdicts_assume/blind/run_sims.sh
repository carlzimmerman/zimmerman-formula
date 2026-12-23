#!/bin/bash
# all simulated skies, two at a time
cd "$(dirname "$0")"
( for r in 1 2; do nice -n 5 python3 -B b3_skies.py asis $r; done ) &
( for r in 3 4; do nice -n 5 python3 -B b3_skies.py asis $r; done; nice -n 5 python3 -B b3_skies.py fast 0 ) &
( for r in 1 2 3; do nice -n 5 python3 -B b3_skies.py fast $r; done ) &
wait
