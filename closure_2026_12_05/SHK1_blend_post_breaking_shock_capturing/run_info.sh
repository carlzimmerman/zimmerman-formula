#!/bin/bash
# SHK1 INFORMATION passes (DEPARTURES D2): fifth 1-D rung dr 6.25e-5 (outputs parts_1d_info.jsonl) then info1d.py.
# kappa = 1/2 and 5.41 FITTED. Adopts nothing.
F=closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing
for rc in "m6 A" "m6 B" "b0.8 A" "b0.8 B" "b0.4 A" "b0.4 B"; do
  free=$(df -k . | awk 'NR==2{printf "%d", $4*1024/1e9}'); [ "$free" -lt 152 ] && { echo "DISK $free stop" >> $F/work/info.log; exit 2; }
  set -- $rc
  caffeinate -i nice -n 17 python3 -I -B -c "
import sys; sys.path.insert(0, '$F'); import run1d, os
run1d.PARTS = os.path.join('$F', 'parts_1d_info.jsonl'); run1d.main('$1', '$2', 6.25e-5)" >> $F/work/info.log 2>&1
done
caffeinate -i nice -n 17 python3 -I -B $F/info1d.py >> $F/work/info.log 2>&1
echo INFO DONE >> $F/work/info.log
