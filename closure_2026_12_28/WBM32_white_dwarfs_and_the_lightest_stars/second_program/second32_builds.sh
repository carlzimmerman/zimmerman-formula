# tables of every row: laws of k and C, then one library a group and case, at most five at a time; then the made-up skies
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
nice -n 6 python3 -B second32_lib.py kc > second32_kc.out 2>&1
{ for c in main steeper flatter ordinary published round long; do for g in L W; do echo "$g $c"; done; done; } | xargs -P 5 -L 1 nice -n 6 python3 -B second32_lib.py build > second32_build.out 2>&1
nice -n 6 python3 -B second32_lib.py join >> second32_build.out 2>&1
