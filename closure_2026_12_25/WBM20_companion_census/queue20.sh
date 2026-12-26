#!/bin/bash
# WBM20: what hidden stars add for every mix of orbits, then every known-answer case. Made-up skies only. Finished parts are skipped, so it can be started again after a stop.
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; N=${2:-4}; O=../../_external_data/wbm20
kick() { [ -f "$O/kick_$1_$2_${3}1.npz" ] || echo "kick $1 $2 $3"; }
known() { local x; x=$(echo "$5" | tr -d '=' ); [ -f "$O/known_old-solved-new_$1_$2${x:+_$x}_main_1_$4.npz" ] || echo "known $1 $2 $3 $4 main $5"; }
go() { sed 's/ *$//' | xargs -P "$N" -L 1 nice -n 8 python3 -B wbm20_pop.py; }
FEET="can alt"
case "$1" in
main) for s in old new solved; do for f in $FEET; do kick $s main $f; done; done | go >> kicks20.out 2>&1
      for k in 100 200 300; do for f in $FEET; do known $f main 8 $k; done; done | go >> known20.out 2>&1;;
mixes) for v in few many short long heavy light loose firm record; do for s in old new solved; do for f in $FEET; do kick $s $v $f; done; done; done | go >> kicks20.out 2>&1;;
rest) { for v in few many short long record heavy light loose firm c- c+ all; do for f in $FEET; do known $f $v 8 400; done; done
        for x in shape=published shape=round shape=long k2=1.0 k2=2.71 fs=0.0 fs=2.0 scale=1.08; do for f in $FEET; do known $f main 8 500 $x; done; done; } | go >> known20.out 2>&1;;
esac
echo "$1 finished $(date '+%H:%M')" >> queue20.log
