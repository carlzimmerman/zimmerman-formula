#!/bin/bash
# after run_mass.sh: real data with each suspect corrected, then the simulated shifts; one process at a time
cd "$(dirname "$0")"; for a in 0 10 20 30 40 50 60; do nice -n 10 python3 d1_real.py $a $((a+10)) || exit 1; done
for a in $(seq 0 40); do nice -n 10 python3 d1_run.py $a $((a+1)) 6 || exit 1; done
