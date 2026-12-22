#!/bin/bash
# A7 part 1: copies of ML_2720 with another random draw k of "has a redshift" and the growth rank; WFI3's second program with build seed 5 + 10 k
set -e; T=$(cd "$1" && pwd); B=$T/run2/ML_2720; Q=closure_2026_12_22   # $1: folder that holds run2, the copies of wfi2_a6_build.sh
for k in 2 3 4 5 6; do D=$T/run2/D$k; [ -e $D ] && { echo exists; exit 1; }; mkdir -p $D/repo/$Q $D/cache $D/cache2 $D/w3s; ln -s $(readlink $B/repo/_external_data) $D/repo/_external_data
  for n in WFI1_what_fell_in WFI2_same_average_company WFI3_second_yardstick; do for s in . second_program; do [ -d $B/repo/$Q/$n/$s ] && { mkdir -p $D/repo/$Q/$n/$s; cp $B/repo/$Q/$n/$s/*.py $D/repo/$Q/$n/$s/; }; done; done
  for f in wfi2_data.pkl wfi2_a4w.pkl; do ln -s $B/cache/$f $D/cache/$f; done; for f in $B/w3s/*; do ln -s $f $D/w3s/$(basename $f); done; rm $D/w3s/part1.pkl   # a link made two lines above
  P=$D/repo/$Q; sed -i '' "s/def mock(seed=1):/def mock(seed=$k):/" $P/WFI2_same_average_company/wfi2_lib.py; sed -i '' "s/ms = np.random.default_rng(1).random/ms = np.random.default_rng($k).random/" $P/WFI2_same_average_company/wfi2_a4.py; sed -i '' "s/def build(s,sky,nkeep=1,seed=5,/def build(s,sky,nkeep=1,seed=$((5+10*k)),/" $P/WFI3_second_yardstick/second_program/sp_sims.py
  echo "draw $k: files changed $(diff -rq $B/repo/$Q $P 2>/dev/null | grep -c '^Files')"
done
