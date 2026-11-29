#!/bin/bash
# RGD1: every run of FROZEN_CRITERIA.md section 4, one process at a time, then the grader and its wrong twin.
cd "$(dirname "$0")" || exit 1
for R in OFF ON A_ONLY B_ONLY HM HP DM DP C6 MUTATE; do
  nice -n 19 python3 -I -B rgd1_rb2.py --run "$R" > /dev/null 2> "runs/rgd1_run_${R}.err" || echo "run $R failed"
done
nice -n 19 python3 -I -B rgd1_grade.py > /dev/null
nice -n 19 python3 -I -B rgd1_grade.py --mutate > /dev/null
echo done
