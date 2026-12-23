#!/bin/bash
# run one program of ROOM under the lane's lock, from the repository root: bash run.sh program args
B=$PWD/closure_2026_12_22/CKP1_clock_five_ways/board
L=
while [ -z "$L" ]; do
  for i in 1 2; do
    mkdir "$B/.py_lock$i" 2>/dev/null && L="$B/.py_lock$i" && break
  done
  [ -z "$L" ] && sleep 5
done
trap 'rmdir "$L"' EXIT
export MGP1_SCRATCH=$PWD/_external_data/ktp1/sc WGH1_TREE=$PWD/_external_data/kwh1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B "$@"
