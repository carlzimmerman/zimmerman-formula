#!/bin/bash
# BL2D2 sequential runner (BL2D1's run.sh with the stabiliser coefficient): one process at a time.
# Usage (repo root): bash run_b2.sh CS GEOM [GEOM ...]   (CS = 0: twin TB, sph E runs of m6 / form rows at 1600, 3200)
# Skips jobs already in the parts file; resumes checkpointed jobs (exit 3); memory_pressure checked before each job.
D=closure_2026_12_04/BL2D2_angular_growth_artefact_or_continuum
CS=$1; shift
run() { # KIND ROW GEOM N
  local pf=$D/parts_$1.jsonl; [ "$CS" = 0 ] && pf=$D/parts_TB_$1.jsonl
  grep -q "\"row\": \"$2\", \"geom\": \"$3\", \"N\": $4," $pf 2>/dev/null && return
  while true; do
    until [ $(memory_pressure | tail -1 | tr -dc 0-9) -ge 20 ]; do sleep 60; done
    caffeinate -i nice -n 17 python3 -I -B $D/bl2d2.py job $1 $2 $3 $4 $CS; rc=$?
    [ $rc -eq 3 ] && continue; break
  done
  [ $rc -ne 0 ] && echo "JOB FAILED rc=$rc $*"
}
if [ "$CS" = 0 ]; then
  for N in 1600 3200; do for R in m6 form_b0.8 form_b0.4; do run E $R sph $N; done; done
  echo "TB DONE"; exit 0
fi
for G in "$@"; do
  # E runs first (the known answer KB-1 lives there), then D
  for N in 800 1600 3200; do for R in form_b0.8 form_b0.4 m6 v3smax; do run E $R $G $N; done; done
  [ "$ONLY_E" = 1 ] && continue
  for N in 800 1600 3200 6400 12800; do for R in m4 m5 m6 n3 v3smax form_b0.4 form_b0.8 twin_b0.8; do run D $R $G $N; done; done
done
echo "RUNNER DONE $*"
