#!/bin/bash
# CCF1: every flux part, 8 processes at a time (each about 6 GB peak, guarded in ccf1_run.py), the primary case first. Restartable: finished parts skip.
# Usage: CCF1_CACHE=<folder outside the repository> bash run_all.sh
cd "$(dirname "$0")"; Z="2.2 2.4 2.6 2.8 3.0 3.2 3.4 3.6 3.8 4.0 4.2 4.4"
echo $Z | tr ' ' '\n' | xargs -P 8 -I{} python3 -B ccf1_run.py tab {}
{
  for g in A C; do for s in 0 1 2 3 4 5 6 7; do for z in $Z; do for f in canonical alt; do echo "prim $z $s $f $g"; done; done; done; done
  for b in lam_x0.5 lam_x2 gam_1.2 gam_1.6 tau_x0.9 tau_x1.1; do for s in 0 1; do for z in 2.2 3.0 4.4; do for f in canonical alt; do echo "br $z $s $f $b"; done; done; done; done
  for s in 0 1 2 3 4 5 6 7; do for z in $Z; do for f in canonical alt; do echo "prim $z $s $f B"; done; done; done
} | xargs -P 8 -L 1 nice -n 10 python3 -B ccf1_run.py
echo "all parts attempted"
