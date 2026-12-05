#!/bin/bash
# BL2D1 sequential runner: one process at a time. Usage (from repo root): bash run.sh GEOM [GEOM ...]
# Skips jobs already in parts_*.jsonl; resumes checkpointed jobs (exit 3); checks memory_pressure before each job.
D=closure_2026_12_04/BL2D1_blend_nonspherical_switch_crossing
for G in "$@"; do
  for N in 800 1600 3200 6400 12800; do
    for R in m4 m5 m6 n3 v3smax form_b0.4 form_b0.8 twin_b0.8; do
      for K in D E; do
        if [ $K = E ]; then
          case $R in form_b0.4|form_b0.8|m6|v3smax) ;; *) continue;; esac
          case $N in 800|1600|3200) ;; *) continue;; esac
        fi
        grep -q "\"row\": \"$R\", \"geom\": \"$G\", \"N\": $N," $D/parts_$K.jsonl 2>/dev/null && continue
        while true; do
          until [ $(memory_pressure | tail -1 | tr -dc 0-9) -ge 20 ]; do sleep 60; done
          caffeinate -i nice -n 17 python3 -I -B $D/bl2d1.py job $K $R $G $N
          rc=$?; [ $rc -eq 3 ] && continue; break
        done
        [ $rc -ne 0 ] && echo "JOB FAILED rc=$rc $K $R $G $N"
      done
    done
  done
done
echo "RUNNER DONE $*"
