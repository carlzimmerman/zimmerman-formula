#!/bin/bash
# CLS1B: works off a list of runs, two at a time; a run that is done is skipped, one that was stopped goes on. queue.sh LIST_FILE
# lines: "vote KIND SEED FOOT READING". A failed run is told in queue.log and the next one starts.
cd "$(dirname "$0")"; D=../../_external_data/cls1b; export D OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
echo "queue starts $(date)" >> $D/queue.log
xargs -P 2 -L 1 sh -c 'f=$(df -k /System/Volumes/Data | tail -1 | awk "{print \$4}"); if [ "$f" -lt 15000000 ]; then echo "disk under 15 GB, not started: $*" >> $D/queue.log; exit 0; fi; echo "start $* $(date)" >> $D/queue.log; nice -n 5 python3 grow.py "$@" >> $D/"$2"_"$3"_"$4"_"$5".log 2>&1; echo "end $* exit $? $(date)" >> $D/queue.log' go < "$1"
echo "queue done $(date)" >> $D/queue.log
