#!/bin/bash
# QAC1: fetch DR3 then DR4 (one ESA async job at a time); on failure (429) wait 12 minutes and retry, up to 15 tries each.
cd "$(dirname "$0")"
for rel in "$@"; do
  for i in $(seq 1 15); do
    [ -s "data/${rel}_crf_pm.fits" ] && break
    echo "$(date '+%H:%M:%S') $rel try $i"
    if nice -n 10 python3 -B qac1_fetch.py "$rel" > "fetch_${rel}.out" 2>&1; then tail -3 "fetch_${rel}.out"; break; fi
    tail -1 "fetch_${rel}.out"; rm -f "data/${rel}_crf_pm.fits"; sleep 720
  done
done
