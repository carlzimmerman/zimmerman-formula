#!/bin/sh
# QW8_QNM_SOLVER -- reproduce every committed artifact.
# Run from this scripts/ directory.  .out files are generated with stderr
# suppressed (house rule: no absolute interpreter paths in committed output).
set -e
cd "$(dirname "$0")"
python3 qw8qnm_run.py      > ../qw8qnm_run.out      2>/dev/null
python3 qw8qnm_controls.py > ../qw8qnm_controls.out 2>/dev/null
python3 qw8qnm_twins.py    > ../qw8qnm_twins.out    2>/dev/null
echo "QW8_QNM_SOLVER run_all OK"
