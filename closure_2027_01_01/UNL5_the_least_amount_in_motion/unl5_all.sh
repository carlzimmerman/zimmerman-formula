#!/bin/bash
# UNL5: every run of the page in the order of `unl5.py list` (known answers, the 24 that count for each footing, then the shown rows and the slow ones), six side by side, then the grade.
# Started once by hand and left alone; it can be started again, a run whose file exists is skipped.
#   nohup bash unl5_all.sh >> ../../_external_data/unl5/all.log 2>&1 &
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE" || exit 1
say() { echo "$(date '+%d %b %H:%M:%S %Z')  $*"; }
say "start (pid $$)"
python3 -B unl5.py list | xargs -P 6 -n 1 nice -n 12 python3 -W ignore -B unl5.py task
say "the runs ended with $?"
python3 -W ignore -B unl5.py grade > /dev/null 2>&1; say "graded, code $? (unl5.out)"
