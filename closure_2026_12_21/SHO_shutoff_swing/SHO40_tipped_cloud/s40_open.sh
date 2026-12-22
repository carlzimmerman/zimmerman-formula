#!/bin/bash
# SHO40: the one run, by FROZEN_CRITERIA.md. Every script refuses if that file is not committed. Simulated copies come first, real speeds of set B after them.
cd "$(dirname "$0")"; P=${1:-4}
python3 -B s40_core.py tables BX $P                                                    || exit 1
python3 -B s40_test.py power $P 48              > power_B.out 2>&1                     || exit 2
python3 -B s40_test.py run B $P                 > test_B.out 2>&1                      || exit 3
python3 -B s40_second.py B                      > second_B.out 2>&1 &
python3 -B s40_second.py B noise=second         > second_B_noise2.out 2>&1 &
python3 -B s40_new.py run                       > new.out 2>&1 &
wait
python3 -B s40_test.py run X $P                 > test_X.out 2>&1
python3 -B s40_test.py run AB $P                > test_AB.out 2>&1
python3 -B s40_second.py AB                     > second_AB.out 2>&1 &
python3 -B s40_second.py X                      > second_X.out 2>&1 &
wait; echo done
