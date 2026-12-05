#!/bin/bash
# BL2D2 D1 information runs (smooth windows); one process at a time; memory_pressure checked.
D=closure_2026_12_04/BL2D2_angular_growth_artefact_or_continuum
job() {
  while true; do
    until [ $(memory_pressure | tail -1 | tr -dc 0-9) -ge 20 ]; do sleep 60; done
    caffeinate -i nice -n 17 python3 -I -B $D/a2_per_l.py job "$@"; rc=$?
    [ $rc -eq 3 ] && continue; break
  done
}
for N in 6400 12800; do
  job m6 $N plain 0.15 0.21; job form_b0.8 $N plain 0.002 0.011; job form_b0.4 $N plain 0.002 0.008
done
job m6 6400 twin 0.15 0.21; job form_b0.8 6400 twin 0.002 0.011; job form_b0.4 6400 twin 0.002 0.008
caffeinate -i nice -n 17 python3 -I -B $D/a2_per_l.py info
