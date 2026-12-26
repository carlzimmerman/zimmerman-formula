#!/bin/bash
# everything of the third task, one process at a time (about a quarter of an hour in all, each part about a minute or less)
cd "$(dirname "$0")"
python3 t11_test.py > out_t11_test.txt 2>&1
all(){ o=$1; f=$2; shift 2; : > $o; for i in "$@"; do python3 $f $i >> $o 2>&1; done; }
all out_t11b.txt t11b_all_conditions.py 1 2 3
all out_t11c.txt t11c_sudden_change.py all
all out_t11d.txt t11d_push_strength.py 3 6 4 1 2 5
all out_t11a.txt t11a_one_answer.py 1 1b 2 2b 3 4 5
python3 t11e_small_checks.py > out_t11e.txt 2>&1
