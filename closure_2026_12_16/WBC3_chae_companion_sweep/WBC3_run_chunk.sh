#!/bin/bash
set -euo pipefail
CH=${1:?usage: run_chae_chunk.sh ch01}
W=${WBC_WORK:?set WBC_WORK to a scratch dir with stage_A_*.npz and pairs_<chunk>.csv}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-python3}
OUT=$W/out_chae_$CH
mkdir -p "$OUT/bulk"
cd "$REPO"
echo "[run_chae_$CH] fetch start $(date -u +%H:%M:%S)"
$PY -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py \
  --stage-a "$W/stage_A_chae.npz" --pairs-csv "$W/pairs_$CH.csv" \
  --tag "chae_$CH" --out-dir "$OUT/bulk" --manifest "$OUT/manifest_chae_$CH.json" \
  --cap-gb 12 --chunk-pairs 5000
echo "[run_chae_$CH] screen start $(date -u +%H:%M:%S)"
$PY "$REPO/closure_2026_12_16/WBC2_wave7A_companion_sweep/wbc2_screen.py" --fits "$OUT/bulk/q1_chae_${CH}_neighbours.fits" \
  --pairs-csv "$W/pairs_$CH.csv" --stage-a "$W/stage_A_chae.npz" \
  --out-dir "$OUT" --tag "chae_$CH"
echo "[run_chae_$CH] done $(date -u +%H:%M:%S)"
