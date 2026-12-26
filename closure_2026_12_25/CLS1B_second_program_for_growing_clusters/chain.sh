#!/bin/bash
# CLS1B: waits for the starts and for every known answer, then the vote: canonical, alt, reading J. Nothing votes if a known answer misses.
cd "$(dirname "$0")"; D=../../_external_data/cls1b; export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
say() { echo "$* $(date)" >> $D/queue.log; }
say "chain starts, pid $$"
while kill -0 ${1:-0} 2>/dev/null && [ -n "$1" ]; do sleep 20; done      # $1: the known answers still running
[ -f checks_h.out ] && grep -q "ALL PASS" checks_h.out || nice -n 5 python3 checks.py h >> $D/checks_h.log 2>&1
grep -q "^ALL PASS" checks.out && grep -q "^ALL PASS" checks_h.out || { say "a known answer is missed: no vote"; exit 1; }
while pgrep -f "grow.py start C" > /dev/null; do sleep 30; done
python3 - <<'PY' || { say "starts are not two of each kind: no vote"; exit 1; }
import json
T = {k: [r['seed'] for r in json.load(open(f'starts_{k}.json')) if r['taken']][:2] for k in 'XC'}; assert all(len(v) == 2 for v in T.values())
L = [f'vote {k} {T[k][i]} {f} N' for f in ('canonical', 'alt') for i in (0, 1) for k in 'XC'] + [f'vote {k} {T[k][0]} {f} J' for f in ('canonical', 'alt') for k in 'XC']
open('list.txt', 'w').write('\n'.join(L) + '\n'); open('votes_per_kind.txt', 'w').write('2\n')
PY
say "known answers pass, starts are there: the vote begins"; ./queue.sh list.txt; say "chain ends"
