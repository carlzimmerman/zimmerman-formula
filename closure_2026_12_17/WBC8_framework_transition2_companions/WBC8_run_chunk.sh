#!/bin/bash
set -euo pipefail
CH=${1:?usage: run_wb8_chunk.sh wb8_01}
W=${WBC_WORK:?set WBC_WORK to the scratch dir with stage array, pairs csv and screen script}
REPO=${REPO:-$(cd "$(dirname "$0")/../../.." && pwd)}
PY=${PY:-python3}
OUT=${OUT:-$W/out_$CH}
mkdir -p "$OUT/bulk"
cd "$REPO"
echo "[run_$CH] fetch start $(date -u +%H:%M:%S)"
$PY -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py \
  --stage-a "$W/stage_A_chae.npz" --pairs-csv "$W/pairs_$CH.csv" \
  --tag "$CH" --out-dir "$OUT/bulk" --manifest "$OUT/manifest_$CH.json" \
  --cap-gb 12 --chunk-pairs 5000
echo "[run_$CH] screen start $(date -u +%H:%M:%S)"
$PY "$W/wbc2_screen_fw.py" --fits "$OUT/bulk/q1_${CH}_neighbours.fits" \
  --pairs-csv "$W/pairs_$CH.csv" --stage-a "$W/stage_A_chae.npz" \
  --out-dir "$OUT" --tag "$CH"
echo "[run_$CH] done $(date -u +%H:%M:%S)"
