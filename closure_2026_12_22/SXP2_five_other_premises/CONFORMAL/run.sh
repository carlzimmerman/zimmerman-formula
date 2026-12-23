#!/bin/bash
# run.sh py|lean : one thread, shared locks of KTN1
cd "$(dirname "$0")/../../.." || exit 9
D=closure_2026_12_22/SXP2_five_other_premises/CONFORMAL; B=$PWD/closure_2026_12_22/KTN1_ten_agents/board
if [ "$1" = py ]; then L=$B/.py_lock; else L=$B/.lean_lock; fi
until mkdir "$L" 2>/dev/null; do sleep 10; done; trap 'rmdir "$L"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [ "$1" = py ]; then
  nice -n 19 python3 -B $D/conformal.py > $D/conformal.out 2>&1; echo "exit $?" >> $D/conformal.out
  CONFORMAL_MUTATE=1 nice -n 19 python3 -B $D/conformal.py > $D/conformal_MUTATE.out 2>&1; echo "exit $?" >> $D/conformal_MUTATE.out
else
  ( cd fable_independent_2026/lean_2026 && nice -n 19 lake env lean -j1 "../../$D/CONFORMAL.lean"; echo "exit $?" ) 2>&1 | sed -e "s#$PWD/##g" -e 's#\.\./\.\./##g' > $D/lean.out
fi
