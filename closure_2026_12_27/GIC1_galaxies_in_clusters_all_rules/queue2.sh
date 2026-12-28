#!/bin/bash
# after the repair (DEPARTURES.md D3 to D5): known answers 2 and 5 again, then the vote where they pass, then the look at the slide
cd "$(dirname "$0")"; B=../../_external_data/gic1
for f in canonical alt; do (for k in 5 2; do python3 -W ignore -B gic1_check.py $k $f > $B/logs/c${k}_$f.log 2>&1; done) & done; wait
python3 -W ignore -B gic1_check.py all || exit 1
(python3 -W ignore -B gic1.py run canonical > $B/logs/run_canonical.log 2>&1) &
(python3 -W ignore -B gic1.py run alt > $B/logs/run_alt.log 2>&1; for a in "20000 1 .2" "20000 2 .2" "20000 3 .2" "80000 1 .2" "80000 2 .2" "20000 1 0"; do python3 -W ignore -B gic1_slide.py $a; done > $B/logs/slide.log 2>&1) &
wait; python3 -W ignore -B gic1_slide.py read >> $B/logs/slide.log 2>&1; echo "queue done $(date)"
