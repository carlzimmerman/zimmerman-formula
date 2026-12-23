#!/bin/sh
# final look, before E's speeds: sample E, counts, moved pairs, planted answers. No real speed of E is graded here.
set -e
python3 s19_buildE.py E > cache/log_E1 2>&1
python3 s20_moved.py BCD > /dev/null 2>&1 &
python3 s20_moved.py E > cache/log_E2 2>&1 &
wait
for a in "canonical .76 0 60" "alt .76 0 60"; do python3 s6_mocks.py E $a > /dev/null 2>cache/log_E3 & done
wait
for a in "canonical 1.4 1.8 20" "canonical .76 .5 20"; do python3 s6_mocks.py E $a > /dev/null 2>cache/log_E3 & done
for v in En0; do python3 s7_sim.py make $v > cache/log_mk_$v 2>&1 & done
wait
for v in En1 Es0a Es1a; do python3 s7_sim.py make $v > cache/log_mk_$v 2>&1 & done
wait
for v in Es0b Es1b; do python3 s7_sim.py make $v > cache/log_mk_$v 2>&1 & done
wait
cat cache/s19_E.txt cache/s20_E.txt cache/s6_E_*.txt > cache/final_before.txt
