#!/bin/sh
# ECS3: every number of this folder, from nothing.  Two chains side by side, each one program at a time.
cd "$(dirname "$0")" || exit 1
run() { nice -n 10 python3 -u "$@"; }
chain1() {
  run ecs3_known.py              > ecs3_known.out 2>&1
  run ecs3_einstein.py           > ecs3_einstein.out 2>&1
  run ecs3_einstein.py half      > ecs3_einstein_S3.out 2>&1
  run ecs3_einstein_C.py         > ecs3_einstein_C.out 2>&1
  run ecs3_band.py               > ecs3_band.out 2>&1
  run ecs3_caseA.py              > ecs3_caseA.out 2>&1
  for k in 0.5 0.9 0.2 0.05 0.01; do run ecs3_caseA_after.py $k > ecs3_caseA_after_$k.out 2>&1; done
  for k in 0.5 0.9 0.2 0.05 0.01; do run ecs3_coreA.py $k > ecs3_coreA_$k.out 2>&1; done
  run ecs3_trapA.py              > ecs3_trapA.out 2>&1
}
chain2() {
  run ecs3_caseC.py              > ecs3_caseC.out 2>&1
  for i in 32 20; do run ecs3_caseC_after.py $i > ecs3_caseC_after_$i.out 2>&1; done
  for i in 32 20; do run ecs3_coreC.py $i > ecs3_coreC_$i.out 2>&1; done
  run ecs3_trapC.py              > ecs3_trapC.out 2>&1
  run ecs3_caseB.py              > ecs3_caseB.out 2>&1
  for k in 0.5 0.9 0.2 0.05 0.01; do run ecs3_caseB_after.py $k > ecs3_caseB_after_$k.out 2>&1; done
  run ecs3_caseB_tables.py       > ecs3_caseB_tables.out 2>&1
}
chain1 &
chain2 &
wait
run ecs3_gather.py               > ecs3_gather.out 2>&1
rm -rf __pycache__
