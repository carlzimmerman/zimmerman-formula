#!/bin/bash
# LGR2B: works off a list of runs, a few at once; a run that is done is skipped, one that was stopped goes on. queue.sh HOW_MANY LIST_FILE
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
xargs -P "$1" -L 1 sh -c 'nice -n 10 python3 go.py "$@" >> ../../_external_data/lgr2b/"$1"_"$2"_"$3"_"$4"_"$5".log 2>&1' go < "$2"
