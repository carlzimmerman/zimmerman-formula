#!/bin/bash
# all orbits, 8 at a time; then nothing else is slow
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
printf '%s\n' "L0 canonical 1 1" "L1 canonical 1 1" "B canonical 1 1" "H any 1 1" "L0 alt 1 1" "L1 alt 1 1" "B alt 1 1" "N any 1 1" "H any 1 5" "H any 0 1" "L0 canonical 0 1" "L1 canonical 0 1" "B canonical 0 1" "L0 alt 0 1" "L1 alt 0 1" "B alt 0 1" | xargs -P 8 -L 1 python3 -B dwp1_clouds.py
