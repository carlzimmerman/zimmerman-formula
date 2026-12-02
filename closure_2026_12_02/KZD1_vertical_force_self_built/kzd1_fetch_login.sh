#!/bin/bash
# KZD1 departure D5: the DR4 fetch runs logged in through the DP9 hook (owner: "Yes, use login", 2026-12-02), one
# async job at a time, after any release-chain fetch has finished; it does not wait for build_catalog.py (fetching is
# light). The credentials path is passed only; no credential value is read or logged here.
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
export DR4_GAIA_CREDENTIALS="$HOME/.gaia_dr4_credentials"
OUT="${1:-$ROOT/../_external_data/kzd1_dr4}"
while ps -axo command | grep -E "g5_parallel_fetch|fetch_nss_dr4|fetch_extract" | grep -v grep >/dev/null; do
  echo "$(date -u +%H:%M:%SZ) release-chain fetch alive; waiting 120 s"
  sleep 120
done
echo "$(date -u +%H:%M:%SZ) no release-chain fetch alive; starting KZD1 DR4 fetch with login"
cd "$HERE" && PYTHONPATH="$ROOT/dr4_push_2026_11_05/DP9_gaia_login_hook${PYTHONPATH:+:$PYTHONPATH}" \
  nice -n 10 python3 -B kzd1_fetch.py --release dr4 --split 4 --out "$OUT"
