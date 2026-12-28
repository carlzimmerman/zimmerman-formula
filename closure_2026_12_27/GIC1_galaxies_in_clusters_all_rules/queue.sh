#!/bin/bash
# waits for known answers 1 and 5, does 2, joins them; only if all pass the voting runs start, one footing beside the other
cd "$(dirname "$0")"; B=../../_external_data/gic1; for p in $(cat $B/logs/check.pids); do while kill -0 $p 2>/dev/null; do sleep 5; done; done
for f in canonical alt; do python3 -W ignore -B gic1_check.py 2 $f > $B/logs/c2_$f.log 2>&1 & done; wait
python3 -W ignore -B gic1_check.py all; grep -q "ALL PASS" gic1_check.out || { echo "known answers failed, no vote"; exit 1; }
for f in canonical alt; do python3 -W ignore -B gic1.py run $f > $B/logs/run_$f.log 2>&1 & done; wait; echo "queue done $(date)"
