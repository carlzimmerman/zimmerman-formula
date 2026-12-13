#!/bin/sh
# QW7_RAR_EXACT_REPLICATION -- run both arms and report the TOTAL wall time.
# Usage (from the repo root): sh qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EXACT_REPLICATION/scripts/run_all.sh
# Each arm writes its own .out/.json next to the lane; this runner writes run_all.out.
set -u
LANE=$(cd "$(dirname "$0")/.." && pwd)
ROOT=$(cd "$LANE/../../.." && pwd)
cd "$ROOT" || exit 2
S=$(python3 -c 'import time; print(time.time())')
OMP_NUM_THREADS=1 python3 -B "$LANE/scripts/rar_exact_replication.py" grade 2>/dev/null
RC1=$?
OMP_NUM_THREADS=1 python3 -B "$LANE/scripts/rar_exact_replication.py" field 2>/dev/null
RC2=$?
E=$(python3 -c 'import time; print(time.time())')
python3 - "$S" "$E" "$RC1" "$RC2" "$LANE" <<'PY'
import json, sys
s, e, r1, r2, lane = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
lines = [f"QW7_RAR_EXACT_REPLICATION -- total wall time {e - s:.1f} s "
         f"(grade exit {r1}, field exit {r2})."]
for stem in ("rar_exact_replication", "rar_field_verification"):
    with open(f"{lane}/{stem}.json") as fh:
        j = json.load(fh)
    lines.append(f"  {stem}: runtime {j['runtime_s']:.1f} s, peak RSS {j['peak_rss_mb']:.1f} MB")
lines.append("  peak RSS is the larger of the two arms (they run sequentially, not summed).")
lines.append("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
             "adopts nothing; changes no gate word.")
text = "\n".join(lines) + "\n"
print(text, end="")
open(f"{lane}/run_all.out", "w").write(text)
PY
exit 0
