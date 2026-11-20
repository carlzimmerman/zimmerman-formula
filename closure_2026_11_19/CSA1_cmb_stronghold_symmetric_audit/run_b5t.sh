#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=4
while kill -0 "$1" 2>/dev/null; do sleep 5; done
for f in B5cT B5aT; do echo "=== $f start $(date +%H:%M:%S)"; nice -n 10 python3 -W ignore csa1_cmb.py fit $f 2>&1 | grep -v "r = self"; done; echo "=== all done $(date +%H:%M:%S)"
