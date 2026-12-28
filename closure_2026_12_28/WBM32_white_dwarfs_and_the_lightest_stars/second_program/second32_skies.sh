# made-up skies, 60 a footing and truth, four at a time; resumes where it stopped
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for f in can alt; do for t in 0 1; do echo "$f $t 0 60"; done; done | xargs -P 4 -L 1 nice -n 6 python3 -B second32_lib.py skies > second32_skies.out 2>&1
