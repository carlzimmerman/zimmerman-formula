#!/bin/bash
# full rerun, about 25 minutes, at most 2 processes. run_mocks.sh keeps the first sealed set and draws a new second one ("make").
cd "$(dirname "$0")"
run(){ o=$1; shift; python3 -W ignore "$@" > $o 2>&1; echo "exit $?" >> $o; }
run s37_solver.out s37_solver.py; run s37_real.out s37_real.py; run s37_pubreal.out s37_pubreal.py; ./run_mocks.sh; run s37_after.out s37_after.py
