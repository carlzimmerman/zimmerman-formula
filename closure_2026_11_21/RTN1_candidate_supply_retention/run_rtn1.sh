#!/bin/bash
# RTN1 runner: the law-off shell runs (jobs.txt from rtn1_amplitudes.py), at most 10 at once, nice 19, isolated.
# Adopts nothing. kappa = 1/2 FITTED; not theory closed.
cd "$(dirname "$0")" || exit 1
mkdir -p runs logs
xargs -P 10 -L 1 sh -c 'nice -n 19 python3 -I -B rtn1_shells.py $0 $@ >> logs/shells.log 2>&1' < jobs.txt
echo ALLDONE >> logs/shells.log
