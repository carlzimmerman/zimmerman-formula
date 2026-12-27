#!/bin/bash
# the 16 skies of the repaired second program; restartable, seven at a time
cd "$(dirname "$0")"; L=../../_external_data/hbm5
seq 0 15 | nice -n 10 xargs -P 7 -L 1 python3 sky2.py >> $L/sky2.log 2>&1
[ $(ls $L/sky2_??.json | wc -l) -eq 16 ] && touch $L/sky2_done || echo "ENDED INCOMPLETE" >> $L/sky2.log
