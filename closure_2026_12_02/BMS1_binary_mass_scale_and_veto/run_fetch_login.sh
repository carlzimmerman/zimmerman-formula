#!/bin/bash
# BMS1 Part A fetch, logged in through DP9 (DEPARTURES D4 amended). One job at a time: DR4, then DR3.
cd "$(dirname "$0")"
ROOT="$(cd ../.. && pwd)"
export PYTHONPATH="$ROOT/dr4_push_2026_11_05/DP9_gaia_login_hook${PYTHONPATH:+:$PYTHONPATH}"
export DR4_GAIA_CREDENTIALS="$HOME/.gaia_dr4_credentials"
for rel in dr4 dr3; do
  [ -s "data/bms1_${rel}_masses.fits" ] && continue
  nice -n 10 python3 -B bms1_fetch.py --release $rel --out data/bms1_${rel}_masses.fits || exit 1
done
