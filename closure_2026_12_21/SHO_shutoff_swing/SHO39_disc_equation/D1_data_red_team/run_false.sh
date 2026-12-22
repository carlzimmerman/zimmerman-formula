#!/bin/bash
# after run_all.sh: the two combined cases, then the false-alarm counts, one process at a time
cd "$(dirname "$0")"; for c in "adv 0 12" "pub 0 12" "plain 0 20" "plain 20 40" "plain 40 60" "het 0 20"; do nice -n 10 python3 d1_false.py $c || exit 1; done
