#!/bin/bash
# WBM32: tables for every kind of hidden star, and the made-up skies. Finished parts are skipped. argv: number of programs at a time
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1; O=../../_external_data/wbm32
{ for v in few many heavy light short long loose firm record; do for f in can alt; do for g in 1 0; do [ -f $O/g$g/kick_${v}_${f}1_1.npz ] || echo "$g tables $v $f"; done; done; done
  for s in 0 20 40; do for f in can alt; do for t in 0 1; do for g in 1 0; do [ -f $O/g$g/skies_${f}_${t}_main_1_$s.npz ] || echo "$g skies $f $t $s 20 main 1"; done; done; done; done
  for t in 0 1; do [ -f $O/g0/skies_can_${t}_main_2_0.npz ] || echo "0 skies can $t 0 60 main 2"; done
} | xargs -P "${1:-8}" -L 1 bash -c 'WBM32_G=$0 nice -n 6 python3 -B wbm32_lib.py "$@"' > queue32.out 2>&1
echo finished >> queue32.out
