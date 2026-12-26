#!/bin/bash
# all finer tables of both programs, four at a time, restartable
cd "$(dirname "$0")"; L=../../_external_data/hbm5
{ for x in "A 3" "C 0" "A 0" "C 6" "A 6"; do for k in 0 1 2 3; do echo first $x $k 4; done; done; for x in "A 3 1" "C 3 0" "A 3 0" "C 0 1" "A 0 1" "C 6 1" "A 6 1"; do for k in 0 1 2 3; do echo second $x $k 4; done; done; } | nice -n 10 xargs -P 4 -L 1 python3 retable.py > $L/tables.log 2>&1
for x in "A 3" "C 0" "A 0" "C 6" "A 6"; do python3 retable.py join1 $x; done >> $L/tables.log 2>&1
for x in "A 3 1" "C 3 0" "A 3 0" "C 0 1" "A 0 1" "C 6 1" "A 6 1"; do python3 retable.py join $x; done >> $L/tables.log 2>&1
touch $L/fine_tables_done
