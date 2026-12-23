#!/bin/sh
# The single command of phase 2:  run_final.sh early   or   run_final.sh full
# Checks the frozen code, gathers the shapes, looks at single galaxies again, measures Q once for that reading.
cd "$(dirname "$0")" || exit 1
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
store=../../../_external_data/sup2_blind
case "$1" in
  early) name=final_early ;;
  full)  name=final_real
         grep -qw END ../../../_external_data/sup2/fetch.log || { echo 'the download is not finished'; exit 1; } ;;
  *) echo 'say early or full'; exit 1 ;;
esac
[ -e $name.json ] && { echo "this reading was already made: $name.json"; exit 1; }
shasum -a 256 -c FROZEN.sha256 || { echo 'the code is not the frozen code'; exit 1; }
clang -O3 -ffast-math -march=native -shared -fPIC -o $store/ring.so ring.c -lm || exit 1
nice -n 10 python3 s2_sources.py ${name}_blocks.txt > ${name}_sources.out 2>&1 || { cat ${name}_sources.out; exit 1; }
nice -n 10 python3 check_singles.py > ${name}_singles.out 2>&1 || { cat ${name}_singles.out; exit 1; }
nice -n 10 python3 final.py --$1 > $name.out 2>&1
s=$?
cat ${name}_sources.out ${name}_singles.out $name.out
rm -f $store/s_*.npy $store/s_index.npz
exit $s
