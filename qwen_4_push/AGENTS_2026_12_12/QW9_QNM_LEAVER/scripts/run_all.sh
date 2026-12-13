#!/bin/sh
# QW9_QNM_LEAVER -- reproduce every number of the lane.
# Run from this directory: sh run_all.sh
set -e
python3 qw9qnm_run.py      > ../qw9qnm_run.out         2> ../qw9qnm_run.err
python3 qw9qnm_controls.py > ../qw9qnm_controls.out    2> ../qw9qnm_controls.err
python3 qw9qnm_twins.py    > ../qw9qnm_twins.out       2> ../qw9qnm_twins.err
echo "QW9_QNM_LEAVER RUN OK"
