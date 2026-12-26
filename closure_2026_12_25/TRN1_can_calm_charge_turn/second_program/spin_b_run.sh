#!/bin/bash
# TRN1B: the runs of spin_b, two at a time
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
run() { nice -n 10 ./spin_b nc=60000 "$@"; }
{ for a in 9.3603e-11 1.1312e-10; do run mb=3e10 rl=31.07 a0=$a lam=.035; run mb=3e10 rl=31.07 a0=$a lam=.07; done; } > spin_b_1.out &
{ for a in 9.3603e-11 1.1312e-10; do run mb=3e9 rl=9.69 a0=$a lam=.035; done; run mb=3e10 rl=31.07 lam=0; run mb=3e10 rl=31.07 lam=.035 same=1; run mb=3e10 rl=31.07 lam=0 plant=.2; run mb=3e10 rl=31.07 lam=.035 aa=.5; } > spin_b_2.out &
wait
