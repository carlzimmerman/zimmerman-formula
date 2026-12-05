#!/bin/bash
# BL2D3 graded MOC runs, one stream per argument group (at most 2 streams at once). Run from the lane folder.
# usage: bash run_rows.sh ROW [ROW ...]
# tend = 1.5 x BL3's T_half at N 51200 (b0.8 0.067709, b0.4 0.044875, m6 0.228209)
tend() { case "$1" in form_b0.8) echo 0.10156;; form_b0.4) echo 0.06731;; m6) echo 0.34231;; esac; }
for ROW in "$@"; do
  for D in 2e-3 1e-3 5e-4 2.5e-4; do
    caffeinate -i nice -n 17 python3 -I -B moc.py row "$ROW" $D 0.02 $(tend "$ROW") | tail -1 > /dev/null
  done
  for XM in 0.04 0.01; do
    caffeinate -i nice -n 17 python3 -I -B moc.py row "$ROW" 5e-4 $XM $(tend "$ROW") | tail -1 > /dev/null
  done
done
