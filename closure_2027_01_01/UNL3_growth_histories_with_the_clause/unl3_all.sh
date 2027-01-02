#!/bin/bash
# UNL3: every run of the page in the order of `unl3.py list` (known answers, body D, heavier galaxies, rows), seven side by side, then the grade.
# Started once by hand and left alone; it can be started again, a run whose file exists is skipped.
#   nohup bash unl3_all.sh >> ../../_external_data/unl3/all.log 2>&1 &
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE" || exit 1
say() { echo "$(date '+%d %b %H:%M:%S %Z')  $*"; }
say "start (pid $$)"
python3 -B unl3.py list | xargs -P 7 -n 1 nice -n 12 python3 -W ignore -B unl3.py task
say "the runs ended with $?"
python3 -W ignore -B unl3.py grade > /dev/null 2>&1; say "graded, code $? (unl3.out)"
