#!/bin/bash
# RAW_CUBE re-fetch (DEPARTURES D2/D8): EB18584 (C) then EB2245 (D, 80.7 % target-flagged by the
# NRAO pipeline); EB2244 not fetched (100 % target-flagged). Each: download, SHA1 check, split, drop raw.
set -e
cd "$(dirname "$0")"
M18584=$(python3 -c "import json;print(json.load(open('provenance.json'))['requests']['18584']['ms'])")
M2245=$(python3 -c "import json;print(json.load(open('provenance.json'))['requests']['2245']['ms'])")
S18584=$(python3 -c "import json;print(json.load(open('provenance.json'))['requests']['18584']['stage'])")
S2245=$(python3 -c "import json;print(json.load(open('provenance.json'))['requests']['2245']['stage'])")
for pair in "18584 $M18584 $S18584" "2245 $M2245 $S2245"; do
  set -- $pair
  echo "=== $1 fetch $(date)"
  python3 fetch_eb_fast.py "$1" "$2"
  python3 verify_eb.py "$1" "$3"
  ./casa68/bin/python raw_cube_reduce.py split --ebs "$1" --drop-raw
  df -h / | tail -1
done
echo "=== ALL DONE $(date)"
