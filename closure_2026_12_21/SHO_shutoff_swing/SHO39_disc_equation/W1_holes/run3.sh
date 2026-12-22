#!/bin/bash
export OMP_NUM_THREADS=1
nice -n 10 python3 w1_capscore.py 300000 >> w1_capscore.out 2>&1
nice -n 10 python3 w1_tab.py clump7 orbit100 orbit30 curm300 curp300 gasp gasm sheetp sheetm sheetm0 pointp pointm shearp shearm whole >> w1_tab.out 2>&1
nice -n 10 python3 w1_mix.py geo67 2 3 >> w1_mix.out 2>&1
nice -n 10 python3 w1_capscore.py 1000000 200000 >> w1_capscore.out 2>&1
nice -n 10 python3 w1_score.py seqhh seqinv depm25 dep25 yukp3 yukp10 yukp1 >> w1_score.out 2>&1
