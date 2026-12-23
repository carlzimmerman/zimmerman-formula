#!/bin/bash
# MFG1: the six main grids and the eighteen variation grids, three at a time, compiled, step length set by the orbit (mfg_step.c); a grid that is there is skipped
cd "$(dirname "$0")"
job() { set -- $1; [ -e "$MFG_CACHE/pool_$1_$2_$3.npz" ] || python3 -W ignore -B mfg_grid.py "$@"; }; export -f job
{ for f in canonical alt; do for w in L H S; do echo "$w $f base"; done; done; for v in gas n1.1 n0.6; do for f in canonical alt; do for w in L H S; do echo "$w $f $v no=64"; done; done; done; } > "$MFG_CACHE/jobs.txt"
xargs -P 3 -I{} bash -c 'job "{} --compiled"' < "$MFG_CACHE/jobs.txt"
