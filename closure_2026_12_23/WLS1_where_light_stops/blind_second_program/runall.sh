# four processes at a time, politely
export OPENBLAS_NUM_THREADS=1
P4() { xargs -P 4 -L 1 nice -n 5 python3 -B; }
printf '%s\n' 'plant.py kids 1000' 'plant.py kids 200' 'plant.py decade 1000' 'plant.py decade 200' | P4
for shp in real plant plant200; do for s in kids decade; do for c in 0 1 2 3; do echo run.py $s lens $shp $c 4; done; done; done | P4
for s in kids decade; do for c in 0 1 2 3 4 5 6 7 8 9 10 11; do echo run.py $s rand real $c 12; done; done | P4
for s in kids decade; do for c in 0 1 2 3; do echo run.py $s rand plant $c 12; done; done | P4
