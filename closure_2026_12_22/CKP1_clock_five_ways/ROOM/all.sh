#!/bin/bash
# pairs in pieces of about 75 s each, the lock given back between them
R=closure_2026_12_22/CKP1_clock_five_ways/ROOM
for t in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30; do
  bash $R/run.sh $R/room_pairs.py run 0 1 || exit 1
  sleep 2
done
