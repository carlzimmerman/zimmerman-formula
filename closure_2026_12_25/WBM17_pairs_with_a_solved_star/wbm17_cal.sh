#!/bin/bash
# WBM17: all made-up spreads and calibration skies, NPROC at a time; no real speed is opened
cd "$(dirname "$0")" || exit 1; N=${NPROC:-3}; ROWS="main near far p1500 err10 g17 kind1 pubshape size16 eh14 alike close"; O=wbm17_forecast.out
[ "$WBM17_SHAPES" = own ] && ROWS="${ROWS/pubshape /}" && O=wbm17_forecast_own.out      # second pass, addendum A
for r in $ROWS; do for f in can alt; do for b in 0 1 2 3; do echo "$r $f $b"; done; done; done | xargs -P $N -L 1 nice -n 10 python3 -B wbm17_read.py template || exit 1
{ for f in can alt; do for t in 0 1; do for s in 1 2 3 4 5; do echo "main $f $t 20 $s"; done; done; done; for r in ${ROWS#main }; do for f in can alt; do for t in 0 1; do for s in 1 2; do echo "$r $f $t 20 $s"; done; done; done; done; } | xargs -P $N -L 1 nice -n 10 python3 -B wbm17_read.py cal || exit 1
nice -n 10 python3 -B wbm17_read.py forecast > $O; echo done
