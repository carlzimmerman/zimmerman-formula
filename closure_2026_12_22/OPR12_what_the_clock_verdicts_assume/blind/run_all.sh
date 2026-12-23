#!/bin/bash
# order of the programs after b1, b2, b2b, b3 (run_sims.sh), b4; at most four processes
cd "$(dirname "$0")"
( for k in asis fast strip; do PART=0,2 nice -n 5 python3 -B b5_move.py $k; done ) &
( for k in asis fast strip; do PART=1,2 nice -n 5 python3 -B b5_move.py $k; done ) &
( nice -n 5 python3 -B b6_ratio.py ASIS; nice -n 5 python3 -B b6_ratio.py OUT; nice -n 5 python3 -B b6_ratio.py HALF ) &
( nice -n 5 python3 -B b6_ratio.py FAST; for r in 0 2 3; do nice -n 5 python3 -B b3_skies.py strip $r; done; nice -n 5 python3 -B b6_ratio.py STRIP ) &
wait
echo all done
