#!/bin/bash
# SUP2: everything up to the checks, for one part. Prints no signal of pairs or groups. bash sup2_run.sh A|C ; then, once: bash sup2_run.sh A|C read
cd "$(dirname "$0")"; L=../../_external_data/sup2/logs; mkdir -p $L; py() { nice -n 5 python3 -B "$@"; }
if [ "$2" = read ]; then
  if [ "$1" = A ]; then py sup2_pairs.py A_decade real; py sup2_pairs.py A_decade real far; py sup2_grade.py B_decade real; py sup2_grade.py W_decade real; else py sup2_pairs.py C_sdss real; py sup2_pairs.py C_deep real; fi; exit
fi
if [ "$1" = A ]; then
  py sup2_sky.py A > $L/skyA.txt || exit 1; cat $L/skyA.txt
  (py sup2_catalog.py A decade > $L/catA.txt) & (py sup2_catalog.py B decade > $L/catB.txt) & (py sup2_catalog.py W decade > $L/catW.txt) & wait; cat $L/catA.txt $L/catB.txt $L/catW.txt
  (py sup2_shear.py A_decade 2 > $L/sA2.txt; py sup2_shear.py B_decade 2 > $L/sB2.txt; py sup2_shear.py A_decade 2 far > $L/sAf.txt) & (py sup2_shear.py A_decade 3 > $L/sA3.txt; py sup2_shear.py B_decade 3 > $L/sB3.txt) & (py sup2_groups_law.py B_decade > $L/lB.txt; py sup2_groups_law.py W_decade 400 > $L/lW.txt; py sup2_shear.py W_decade 2 > $L/sW2.txt) & wait; tail -qn 1 $L/s[ABW]*.txt
  py sup2_pairs.py A_decade checks; py sup2_pairs.py A_decade checks far | tail -4; py sup2_grade.py B_decade checks; py sup2_grade.py W_decade checks
else
  py sup2_sky.py C > $L/skyC.txt || exit 1; cat $L/skyC.txt; (py sup2_catalog.py C sdss > $L/catC.txt) & (py sup2_catalog.py C deep > $L/catD.txt) & wait; cat $L/catC.txt $L/catD.txt
  (py sup2_shear.py C_sdss 2 > $L/sC2.txt; py sup2_shear.py C_deep 2 > $L/sD2.txt) & (py sup2_shear.py C_sdss 3 > $L/sC3.txt; py sup2_shear.py C_deep 3 > $L/sD3.txt) & wait; tail -qn 1 $L/s[CD][23].txt; py sup2_pairs.py C_sdss checks; py sup2_pairs.py C_deep checks
fi
