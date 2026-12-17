#!/bin/bash
set -euo pipefail
CH=${1:?usage: run_la_chunk.sh la01}
W=${WBC_WORK:?set WBC_WORK to a scratch dir with stage_A_*.npz and pairs_<chunk>.csv}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
PY=${PY:-python3}
OUT=$W/out_$CH
mkdir -p "$OUT/bulk"
cd "$REPO"
echo "[run_$CH] fetch start $(date -u +%H:%M:%S)"
$PY -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py \
  --stage-a "$W/stage_A_chae.npz" --pairs-csv "$W/pairs_$CH.csv" \
  --tag "$CH" --out-dir "$OUT/bulk" --manifest "$OUT/manifest_$CH.json" \
  --cap-gb 12 --chunk-pairs 5000
echo "[run_$CH] screen start $(date -u +%H:%M:%S)"
$PY "$REPO/closure_2026_12_16/WBC4_framework_lowacc_sweep/WBC4_screen_fw.py" --fits "$OUT/bulk/q1_${CH}_neighbours.fits" \
  --pairs-csv "$W/pairs_$CH.csv" --stage-a "$W/stage_A_chae.npz" \
  --out-dir "$OUT" --tag "$CH"
echo "[run_$CH] done $(date -u +%H:%M:%S)"
