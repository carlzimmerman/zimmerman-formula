#!/bin/bash
# UNL5 addendum 1: the 86 runs of unl5_mix.py (the two checks of the slicing first), five side by side, then the table.
#   nohup bash unl5_mix_all.sh >> ../../_external_data/unl5/mix/all.log 2>&1 &
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE" || exit 1
say() { echo "$(date '+%d %b %H:%M:%S %Z')  $*"; }
say "start (pid $$)"
python3 -B unl5_mix.py list | xargs -P 5 -n 1 nice -n 12 python3 -W ignore -B unl5_mix.py task
say "the runs ended with $?"
python3 -W ignore -B unl5_mix.py table > /dev/null 2>&1; say "table made, code $? (unl5_MIX.out)"
