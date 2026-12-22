#!/bin/bash
# SHO39: the one opening of the kept-back galaxies, by ADDENDUM_A13. Runs only when that file is committed and unchanged.
cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1
python3 -c "import s39_final as Z,sys; sys.exit(0 if Z.frozen() else 1)" || { echo "refused: ADDENDUM_A13.md is not committed"; exit 1; }
echo "rules: $(git log -1 --format='%h %ci' -- ../ADDENDUM_A13.md)"
mkdir -p open
# hypotheses H1 to H5, set B first, then both halves, then the galaxies without a resolution statement
for s in B AB X; do nice -n 5 python3 s39_final.py all $s > open/final_$s.out 2>&1; nice -n 5 python3 s39_dip.py $s > open/dip_$s.out 2>&1; nice -n 5 python3 s39_beside.py $s > open/beside_$s.out 2>&1; done
# part 1 of A12, unchanged
(nice -n 5 python3 s39_part1.py B; nice -n 5 python3 s39_part1.py AB; python3 s39_part1.py print) > open/part1.out 2>&1 &
# mass-model ingredients of the clouds (no speeds), then the finalists
for k in 0 1 2 3; do nice -n 5 python3 E4_cold_dark_energy/e4_make.py $k 4 BX > open/make_$k.out 2>&1 & done; wait
for s in B AB X; do nice -n 5 python3 s39_cand.py all $s > open/cand_$s.out 2>&1; done
grep -il "error\|traceback" open/*.out; echo "opened"
