export OMP_NUM_THREADS=1
for s in 1 2; do for n in slow quick; do for p in 0 1 2 3 4 5 6 7 8 9 10 11; do echo "$n $s $p 12"; done; done; done | nice xargs -L1 -P3 python3 -B s2_model.py lib > s2_lib.out 2>&1
