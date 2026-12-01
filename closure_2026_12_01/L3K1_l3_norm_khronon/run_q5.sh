#!/bin/bash
# L3K1 Q5: KA-K5 (LAW plant) then the lane's mu (L3K1 plant); single thread, nice. KO2_CACHE = a KO2 cache outside the repo.
set -e
cd "$(dirname "$0")"
for p in LAW L3K1; do
  L3K1_PLANT=$p nice -n 10 /usr/bin/time -p python3 -I -B l3k1_ko2B.py --layout MU > logs/q5_$p.txt 2>&1
done
