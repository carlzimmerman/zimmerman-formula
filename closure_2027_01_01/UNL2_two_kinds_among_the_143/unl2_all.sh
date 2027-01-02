#!/bin/bash
# UNL2: every piece of the page, seven side by side, then the grade. Started once by hand and left alone; it can be started again,
# a piece whose file exists is skipped.
#   nohup bash unl2_all.sh >> ../../_external_data/unl2/all.log 2>&1 &
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE" || exit 1
say() { echo "$(date '+%d %b %H:%M:%S %Z')  $*"; }
say "start (pid $$)"
( echo alt:sky:M; echo alt:sky:O; python3 -B unl2.py list | grep -v sky ) | xargs -P 7 -n 1 nice -n 12 python3 -W ignore -B unl2.py task
say "the pieces ended with $?"
python3 -W ignore -B unl2.py grade > /dev/null 2>&1; say "graded, code $? (unl2.out)"
