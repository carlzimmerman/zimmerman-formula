#!/bin/bash
# the store of hidden stars, three at a time
export OMP_NUM_THREADS=1
nice -n 10 python3 -B hidden.py N C S > h1.tmp 2>&1 &
nice -n 10 python3 -B hidden.py N C Q > h2.tmp 2>&1 &
(nice -n 10 python3 -B hidden.py U C S; nice -n 10 python3 -B hidden.py U C Q; nice -n 10 python3 -B hidden.py R C SQ) > h3.tmp 2>&1 &
wait
(nice -n 10 python3 -B hidden.py N HI Q) > h4.tmp 2>&1 &
(nice -n 10 python3 -B hidden.py N LO Q) > h5.tmp 2>&1 &
(for p in HI LO; do nice -n 10 python3 -B hidden.py U $p Q; nice -n 10 python3 -B hidden.py R $p Q; done) > h6.tmp 2>&1 &
wait
cat h?.tmp > hidden.out; rm h?.tmp
