#!/bin/bash
# WBM17 addendum B: mended spreads and calibration skies, NPROC at a time; opens no real speed
cd "$(dirname "$0")" || exit 1; N=${NPROC:-4}; ROWS="main near far p1500 err10 g17 kind1 size16 eh14 alike close"; O=wbm17_mended_forecast.out
[ "$WBM17_SHAPES" = first ] && ROWS="main pubshape" && O=wbm17_mended_forecast_first.out
{ for r in $ROWS; do for f in can alt; do for b in 0 1 2 3; do echo "$r $f $b 1"; [ $r = main ] && echo "$r $f $b 2" && echo "$r $f $b 3"; done; done; done; } | xargs -P $N -L 1 nice -n 10 python3 -B wbm17_mended.py template || exit 1
{ for f in can alt; do for t in 0 1; do for s in 1 2 3 4 5; do echo "main $f $t 20 $s"; done; done; done; for r in ${ROWS#main }; do for f in can alt; do for t in 0 1; do for s in 1 2; do echo "$r $f $t 20 $s"; done; done; done; done; } | xargs -P $N -L 1 nice -n 10 python3 -B wbm17_mended.py cal || exit 1
nice -n 10 python3 -B wbm17_mended.py forecast > $O; echo done
