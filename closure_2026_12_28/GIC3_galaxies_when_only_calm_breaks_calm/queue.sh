#!/bin/bash
# three lanes at once, one per set; then the known answers are joined and the page is graded
cd "$(dirname "$0")"; B=../../_external_data/gic3; r() { python3 -W ignore -B gic3.py run $1 $2 >> $B/logs/$1.log 2>&1; }; c() { python3 -W ignore -B gic3_check.py $1 $2 >> $B/logs/check.log 2>&1; }
(r canonical alone; c 2 canonical; c 1; for p in vote many rows few; do r canonical $p; done) &
(r alt4 alone; c 2 alt4; for p in vote many rows few; do r alt4 $p; done) &
(r alt5 alone; c 2 alt5; r alt5 vote) &
wait; python3 -W ignore -B gic3_check.py all > $B/logs/all.log 2>&1 && python3 -W ignore -B gic3.py grade > $B/logs/grade.log 2>&1; echo "queue done $(date)"
