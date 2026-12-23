#!/bin/sh
# once the voting clocks are moved, one of the two move workers' places goes to the skies, read from the far end
cd "$(dirname "$0")" || exit 1
S=../../_external_data/lhl1b
until [ "$(ls $S/mv | grep -v '\.t$' | grep -c -E 'none_0|kwh_5_|one_2_|kwh_3.5')" -ge 40 ]; do sleep 10; done
if [ -n "$1" ]; then pkill -P "$1"; kill "$1"; fi
sleep 3
NPROC=2 python3 -W ignore -B lhl1b_pairs.py skyback > $S/skyback.log 2>&1
