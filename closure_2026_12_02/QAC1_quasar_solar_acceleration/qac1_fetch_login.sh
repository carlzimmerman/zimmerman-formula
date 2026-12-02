#!/bin/bash
# QAC1 fetch, logged in through DP9 (departure D1). One job at a time; on failure wait 10 minutes, up to 10 tries each.
cd "$(dirname "$0")"
ROOT="$(cd ../.. && pwd)"
export PYTHONPATH="$ROOT/dr4_push_2026_11_05/DP9_gaia_login_hook${PYTHONPATH:+:$PYTHONPATH}"
export DR4_GAIA_CREDENTIALS="$HOME/.gaia_dr4_credentials"
for rel in "$@"; do
  for i in $(seq 1 10); do
    [ -s "data/${rel}_crf_pm.fits" ] && break
    echo "$(date '+%H:%M:%S') $rel try $i (logged in via DP9)"
    if nice -n 10 python3 -B qac1_fetch.py "$rel" > "fetch_${rel}.out" 2>&1; then tail -3 "fetch_${rel}.out"; break; fi
    tail -1 "fetch_${rel}.out"; rm -f "data/${rel}_crf_pm.fits" "data/${rel}_crf_pm.fits.error"; sleep 600
  done
done
