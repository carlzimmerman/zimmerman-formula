#!/bin/bash
# WBM27 step 5: kicks (3 at once), then skies (4 at once), then the sum. Made-up skies only.
cd "$(dirname "$0")" || exit 1
for v in zone zone- zone+; do for f in can alt; do for s in old new solved; do echo "$s $v $f"; done; done; done | xargs -P 3 -L 1 python3 -B wbm27_sky.py kick
for x in "can 6 100" "can 6 200" "can 6 300" "can 6 400" "alt 6 100" "alt 6 200" "alt 6 300" "alt 6 400"; do echo "$x"; done | xargs -P 4 -L 1 python3 -B wbm27_sky.py sky
python3 -B wbm27_sky.py sum > sum.out 2>&1; cat sum.out; echo "queue27 done"
