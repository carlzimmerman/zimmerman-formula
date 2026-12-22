#!/bin/bash
# SHO38 step 3: sealed samples with the frozen beams (beams) and with every curve blurred (allblur), analysed right and with no beam (MUTATE). About two minutes on eight processes.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1; mkdir -p parts
for s in beams allblur; do python3 -B s38_mocks.py make $s 24 > sealed_$s.sha & done; wait
for p in 0 1 2 3 4 5 6 7; do
  ( for s in beams allblur; do python3 -B s38_mocks.py open $s $p/8 > parts/sealed_${s}_$p.txt; python3 -B s38_mocks.py open $s $p/8 MUTATE > parts/sealed_${s}_mut_$p.txt; done ) &
done; wait
( for s in beams allblur; do python3 -B s38_sealed.py $s; python3 -B s38_sealed.py $s MUTATE; done ) > s38_sealed.out
