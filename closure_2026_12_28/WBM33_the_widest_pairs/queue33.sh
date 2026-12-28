#!/bin/bash
# WBM33: the parts for every kind of hidden star, orbit shape and orbit size. Finished ones are skipped. argv: programs at a time
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
{ for f in can alt; do for v in main few many heavy light short long loose firm record k100 k134; do echo "parts $v $f a10 main"; done; for s in a4 a16; do echo "parts main $f $s main"; done; for z in steep flat short far; do echo "parts main $f a10 $z"; done; done; } | xargs -P "${1:-5}" -L 1 nice -n 6 python3 -B wbm33_lib.py > queue33.out 2>/dev/null
echo finished >> queue33.out
