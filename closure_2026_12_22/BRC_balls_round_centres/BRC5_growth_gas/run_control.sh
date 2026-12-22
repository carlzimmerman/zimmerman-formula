#!/bin/bash
# controls one after the other: must exit 0, then the altered run must exit 1, then the mesh against exact balls
cd "$(dirname "$0")" || exit 9; export PYTHONWARNINGS=ignore
nice -n 10 python3 -B law.py > /dev/null; nice -n 10 python3 -B mesh.py control > /dev/null; echo "control exit $? (must be 0)" > control_exits.txt; nice -n 10 python3 -B mesh.py control MUTATE > /dev/null; echo "MUTATE exit $? (must be 1)" >> control_exits.txt
nice -n 10 python3 -B exact.py canonical > /dev/null; echo "exact exit $?" >> control_exits.txt
