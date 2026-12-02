#!/bin/bash
# RPC1 departure D1: wait until no release-chain fetch is alive, then run the frozen
# fetch once through the DP9 login hook. The credentials path comes from the caller's
# environment (DR4_GAIA_CREDENTIALS); no credential value is ever read here.
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
while ps -axo command | grep -E "g5_parallel_fetch|fetch_nss_dr4|fetch_extract" | grep -v grep >/dev/null; do
  echo "$(date -u +%H:%M:%SZ) release-chain fetch alive; waiting 120 s"
  sleep 120
done
echo "$(date -u +%H:%M:%SZ) no release-chain fetch alive; starting RPC1 fetch with login"
cd "$HERE" && PYTHONPATH="$ROOT/dr4_push_2026_11_05/DP9_gaia_login_hook${PYTHONPATH:+:$PYTHONPATH}" \
  nice -n 10 python3 -B rpc1_fetch_dr4.py
