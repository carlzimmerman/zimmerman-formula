#!/bin/bash
# all discs, two processes; BLW3_SCRATCH must hold table.npz
cd "$(dirname "$0")"
for r in far; do
  for k in 0 1; do nice -n 10 python3 -B blw3_push.py $r $k 2 & done; wait
  python3 -B blw3_push.py $r join 2
  for k in 0 1; do BLW3_NEAR=n nice -n 10 python3 -B blw3_push.py $r $k 2; done; BLW3_NEAR=n python3 -B blw3_push.py $r join 2
done
