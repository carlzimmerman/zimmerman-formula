#!/bin/bash
# BMS1: wait until no release-chain archive fetch is alive, then one query at a time (DR3 rehearsal, then DR4).
cd "$(dirname "$0")"
busy() { ps -axo command | grep -E "[f]etch_nss_dr4.py|[f]etch_extract_dr4.py|[f]etch_cones|[v]et1_fetch.py|[s]pm1_fetch" >/dev/null; }
for rel in dr3 dr4; do
  while busy; do sleep 60; done
  python3 -B bms1_fetch.py --release $rel --out data/bms1_${rel}_masses.fits || exit 1
done
