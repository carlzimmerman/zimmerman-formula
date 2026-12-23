#!/bin/bash
# one process, low priority: run.sh <name of the log in cache> <arguments of thq1.py>
cd "$(dirname "$0")"; l=$1; shift; export OMP_NUM_THREADS=1; exec nice -n 10 python3 -B thq1.py "$@" > cache/$l.log 2>&1
