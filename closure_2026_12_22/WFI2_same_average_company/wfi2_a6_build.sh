#!/bin/bash
# WFI2 addendum A6, step 2: copies of the programs of WFI1 to WFI3 with another sky area, outside git. wfi2_a6_build.sh <folder of wfi2_a5_build.py> <new folder>; reads no speed.
set -e; A5=$(cd "$1" && pwd); mkdir -p "$2"; T=$(cd "$2" && pwd); C22=$(cd "$(dirname "$0")/.." && pwd)
for x in ML:3833 ML:2720 ML:2600 ML:3000 M:2720 B:2720; do
  c=${x%%:*}; a=${x#*:}; D=$T/${c}_$a; [ -e "$D" ] && { echo "exists: ${c}_$a"; exit 1; }; mkdir -p $D/repo/closure_2026_12_22 $D/cache $D/cache2 $D/cache3; ln -s $A5/$c/repo/_external_data $D/repo/_external_data
  for n in WFI1_what_fell_in WFI2_same_average_company WFI3_second_yardstick; do for s in . second_program blind_repeat; do [ -d $C22/$n/$s ] && { mkdir -p $D/repo/closure_2026_12_22/$n/$s; cp $C22/$n/$s/*.py $D/repo/closure_2026_12_22/$n/$s/; }; done; done
  P=$D/repo/closure_2026_12_22; sed -i '' "s/AREA, MEAS = 3833\., /AREA, MEAS = $a., /" $P/WFI2_same_average_company/wfi2_lib.py; sed -i '' "s/^AREA = 3833\.0 /AREA = $a.0 /" $P/WFI2_same_average_company/second_program/common.py; sed -i '' "s/)\.value\*3833\/41252/).value*$a\/41252/" $P/WFI3_second_yardstick/second_program/sp_sky.py
  # amendment A6: lower floors of the simulated galaxies
  sed -i '' "s/x\['obs_sm'\] > 10 \*\* 9\.5)/x['obs_sm'] > 10 ** 9.1)/; s/ms \& (lm >= 10\.35)/ms \& (lm >= 9.95)/" $P/WFI2_same_average_company/wfi2_lib.py; sed -i '' "s/ms \& (lm >= 10\.35)/ms \& (lm >= 9.95)/" $P/WFI2_same_average_company/wfi2_a4.py
  sed -i '' "s/astype(float)), 10\.35), scales/astype(float)), 9.95), scales/; s/rk=np\.zeros(len(lm))), 10\.0), scales/rk=np.zeros(len(lm))), 9.7), scales/" $P/WFI3_second_yardstick/wfi3.py
  echo "${c}_$a: lines changed $(diff -r $C22 $P 2>/dev/null | grep -c '^> '), files changed $(diff -rq $C22 $P 2>/dev/null | grep -c '^Files'); floors 9.1 $(grep -c '10 \*\* 9\.1)' $P/WFI2_same_average_company/wfi2_lib.py), 9.95 $(cat $P/WFI2_same_average_company/wfi2_lib.py $P/WFI2_same_average_company/wfi2_a4.py $P/WFI3_second_yardstick/wfi3.py | grep -c '9\.95)'), 9.7 $(grep -c '9\.7), scales' $P/WFI3_second_yardstick/wfi3.py); area $a in $(grep -rlE "$a" $P --include=wfi2_lib.py --include=common.py --include=sp_sky.py | wc -l | tr -d ' ') of 3 files"
done
