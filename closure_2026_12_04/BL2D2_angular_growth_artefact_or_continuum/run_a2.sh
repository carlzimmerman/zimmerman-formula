#!/bin/bash
# BL2D2 route A2 runner: one process at a time; memory_pressure checked before each job; exit 3 = resume.
D=closure_2026_12_04/BL2D2_angular_growth_artefact_or_continuum
job() {
  while true; do
    until [ $(memory_pressure | tail -1 | tr -dc 0-9) -ge 20 ]; do sleep 60; done
    caffeinate -i nice -n 17 python3 -I -B $D/a2_per_l.py job "$@"; rc=$?
    [ $rc -eq 3 ] && continue; break
  done
}
for R in form_b0.8 form_b0.4 m6; do for N in 800 1600 3200 6400 12800; do job $R $N; done; done
job form_b0.8 6400 twin
caffeinate -i nice -n 17 python3 -I -B $D/a2_per_l.py grade
