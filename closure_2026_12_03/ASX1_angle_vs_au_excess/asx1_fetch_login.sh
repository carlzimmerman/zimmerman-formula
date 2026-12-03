#!/bin/bash
# ASX1 Amendment A1 fetch, logged in through DP9. Waits while any other lane's TAP fetch is alive, then runs the two
# jobs one after the other. The credentials path comes from the owner's standard location; no credential is read here.
# Usage: bash asx1_fetch_login.sh <scratch dir> <sample V copy>
cd "$(dirname "$0")"
ROOT="$(cd ../.. && pwd)"
while ps -axo command | grep -E "q1_cones_dr4|g5_parallel_fetch|fetch_nss_dr4|fetch_extract|_fetch_login\.sh|_fetch_dr4\.py|qac1_fetch|kzd1_fetch|bms1_fetch" | grep -v -E "grep|asx1_fetch" >/dev/null; do
  echo "$(date -u +%H:%M:%SZ) another TAP fetch alive; waiting 120 s"; sleep 120
done
echo "$(date -u +%H:%M:%SZ) no other TAP fetch alive; starting (logged in via DP9)"
export PYTHONPATH="$ROOT/dr4_push_2026_11_05/DP9_gaia_login_hook${PYTHONPATH:+:$PYTHONPATH}"
export DR4_GAIA_CREDENTIALS="$HOME/.gaia_dr4_credentials"
nice -n 10 python3 -B asx1_fetch.py "$1" "$2"
