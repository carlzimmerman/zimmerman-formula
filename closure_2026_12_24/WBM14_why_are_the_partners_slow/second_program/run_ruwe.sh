#!/bin/bash
export OMP_NUM_THREADS=1
while pgrep -f "[s]kiesD.py" > /dev/null; do sleep 5; done
(nice -n 10 python3 -B hidden_ruwe.py U C SQ; nice -n 10 python3 -B hidden_ruwe.py R C SQ) > rw1.tmp 2>&1 &
nice -n 10 python3 -B hidden_ruwe.py N C S > rw2.tmp 2>&1 &
nice -n 10 python3 -B hidden_ruwe.py N C Q > rw3.tmp 2>&1 &
wait
for l in U R N; do nice -n 10 python3 -B dress_ruwe.py main $l > rw5$l.tmp 2>&1 & done
wait
cat rw*.tmp > ruwe.out; rm rw*.tmp
