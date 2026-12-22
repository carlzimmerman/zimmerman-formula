#!/bin/bash
# rerun of the simulated-galaxy test and of the set-A rehearsal after a change of the fitting tool
cd "$(dirname "$0")"
mkdir -p parts/old; mv parts/test_*.json parts/old/ 2>/dev/null; rm -f parts/final_A_*.json
for b in 0 4; do for k in 0 1 2 3; do i=$((b+k)); nice -n 5 python3 -B s39_test.py sealed $i > /dev/null 2>> parts/old/err.txt & nice -n 5 python3 -B s39_test.py own $i > /dev/null 2>> parts/old/err.txt & done; wait; done
python3 -B s39_test.py print > s39_test.out
nice -n 5 python3 -B s39_final.py all A > s39_final_A.out
