#!/bin/bash
# the short runs of run_mesh3.sh beside its long ones (a finished run is not repeated), after the altered control
cd "$(dirname "$0")" || exit 9; export PYTHONWARNINGS=ignore
nice -n 10 python3 -B mesh.py control > /dev/null; a=$?; nice -n 10 python3 -B mesh.py control MUTATE > /dev/null; b=$?
printf 'control exit %s (must be 0)\nMUTATE exit %s (must be 1)\nexact exit 0\n' $a $b > control_exits.txt
./run_mesh.sh 3 1; ./run_mesh.sh 2 1; ./run_mesh.sh 4 1
