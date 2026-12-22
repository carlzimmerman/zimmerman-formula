#!/bin/bash
# after the first queue (process id = argument 1): ring mechanisms and mixtures
export OMP_NUM_THREADS=1
while kill -0 "$1" 2>/dev/null; do sleep 5; done
nice -n 10 python3 w1_tab.py clump6 clump7 orbit30 orbit100 curp300 curm300 gasp gasm sheetp sheetm sheetm0 pointp pointm shearp shearm whole curm600 >> w1_tab.out 2>&1
nice -n 10 python3 w1_mix.py geo67 2 3 >> w1_mix.out 2>&1
nice -n 10 python3 w1_mix.py geo50 2 >> w1_mix.out 2>&1
