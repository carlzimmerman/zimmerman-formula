#!/bin/bash
# run.sh jobs.txt outdir : three at a time, low priority; each line "name key=value ..."
export OMP_NUM_THREADS=1 X="$2"
xargs -P 3 -L 1 sh -c 'n=$0; nice -n 10 "$X/blind" "$@" out="$X/$n.prof" > "$X/$n.log" 2>&1' < "$1"
