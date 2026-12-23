#!/bin/bash
# SUP2: one reading (ADDENDUM_A3.md). First:  bash sup2_reading.sh early|full checks   (builds all samples from the blocks on disk, prints checks only)
# then, once, after the checks are committed:  bash sup2_reading.sh early|full read     (pairs, groups, joins, singles; refuses a second time)
cd "$(dirname "$0")"; R=$1; O=reading_$R; mkdir -p $O; case $R in early|full) ;; *) echo "early or full"; exit 1;; esac
if [ "$2" = checks ]; then
  [ $R = full ] && { grep -qw END: ../../_external_data/sup2/fetch.log || { echo "the download is not finished"; exit 1; }; }
  ls ../../_external_data/sup2/raw | grep -v tmp | sort > $O/blocks.txt; python3 -B sup2_share.py | tee $O/share.txt
  bash sup2_run.sh A > /dev/null 2>&1; bash sup2_run.sh C > /dev/null 2>&1; for f in A_decade A_decadefar B_decade W_decade C_sdss C_deep; do mv sup2_${f}_checks.out $O/ || echo "NO CHECKS for $f"; done; grep -h -c "FAIL" $O/*_checks.out; grep -H "FAIL\|(e)\|noise on Q" $O/*_checks.out
elif [ "$2" = read ]; then
  [ -e $O/sup2_join.json ] && { echo "this reading was already made"; exit 1; }
  bash sup2_run.sh A read > /dev/null 2>&1; bash sup2_run.sh C read > /dev/null 2>&1; for f in A_decade A_decadefar B_decade W_decade C_sdss C_deep; do mv sup2_${f}_real.out sup2_$f.json $O/ || echo "NO READING for $f"; done; cp sup2_A_kids.json sup2_B_kids.json $O/
  python3 -B sup2_join.py $O; python3 -B sup2_singles.py read _$R; mv sup2_singles_$R.out sup2_singles_$R.json $O/
fi
