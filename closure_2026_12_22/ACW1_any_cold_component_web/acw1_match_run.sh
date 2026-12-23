#!/bin/bash
# ACW1: the steered search in all the readings asked for by REVIEW_1.md; ACW1_OUT must be set. ./acw1_match_run.sh [at once]
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
one() { n=$(echo "$*" | tr ' =' '__'); python3 -B acw1_match.py "$@" > "$ACW1_OUT/match2_$n.txt" 2>&1; }
export -f one; printf '%s\n' "canonical seeds=1 smooth mock" "alt seeds=1 smooth mock" "canonical seeds=1 mock" "alt seeds=1 mock" "canonical seeds=1 mock web=canonicale0z2" "alt seeds=1 mock web=alte0z2" "canonical seeds=1 smooth" "alt seeds=1 smooth" "canonical seeds=1 mock free" "alt seeds=1 mock free" "canonical seeds=1" "alt seeds=1" | xargs -P ${1:-3} -L 1 bash -c 'one "$@"' x
