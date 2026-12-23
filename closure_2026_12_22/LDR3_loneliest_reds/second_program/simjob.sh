#!/bin/sh
python3 s7_sim.py make $1 > cache/log_mk_$1.txt 2>&1 && python3 s8_simfit.py $1 $2 $3 > cache/log_fit_$1.txt 2>&1
