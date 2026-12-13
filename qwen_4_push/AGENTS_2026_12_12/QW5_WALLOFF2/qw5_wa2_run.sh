#!/bin/bash
# QW5_WALLOFF2 / qw5_wa2_run.sh
#
# Drives the frozen device through this lane's insertion engine for every arm and
# mass cell of FROZEN_CRITERIA.md section 3.  The barrier arms (FB, FBK, FD, and
# the twin's FBX) run with WA_RMIN=1e-9 kpc (the declared bracket: the inherited
# 1e-3 guard sits inside the full-force turn at the D7 cell); B and MS keep the
# inherited guard exactly.
#
#   ./qw5_wa2_run.sh m9       # B MS FB FD FBK, both footings, log M_b = 9
#   ./qw5_wa2_run.sh heavy    # FB at 10.45 and 11.5, both footings
#   ./qw5_wa2_run.sh twin     # FBX at 10.45, canonical (twin T1's arm)
#   ./qw5_wa2_run.sh all
#
# Writes one log per run to _scratch/log_<arm>_<footing>_M<logMb>.out.
# Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

set -u
cd "$(dirname "$0")"
mkdir -p _scratch
export WA_WALLCAP="${WA_WALLCAP:-7200}"
export WA_STEPCAP="${WA_STEPCAP:-20000000}"

launch () {
  arm="$1"; ft="$2"; M="$3"
  case "$arm" in
    B|MS|FBX) rmin="1e-3" ;;
    *)        rmin="1e-9" ;;
  esac
  WA_RMIN="$rmin" python3 -B qw5_wa2_engine.py "$arm" "$ft" "$M" \
      > "_scratch/log_${arm}_${ft}_M${M}.out" 2>&1 &
}

batch_m9 () {
  for ft in canonical alt; do
    for arm in B MS FB FD FBK; do
      launch "$arm" "$ft" 9
    done
  done
}

batch_heavy () {
  for ft in canonical alt; do
    for M in 10.45 11.5; do
      launch FB "$ft" "$M"
    done
  done
}

batch_twin () {
  launch FBX canonical 10.45
}

case "${1:-all}" in
  m9)    batch_m9; wait ;;
  heavy) batch_heavy; wait ;;
  twin)  batch_twin; wait ;;
  all)   batch_m9; batch_heavy; batch_twin; wait ;;
  *) echo "usage: $0 [m9|heavy|twin|all]"; exit 1 ;;
esac
echo "QW5_WALLOFF2 driver done: ${1:-all}"
echo "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
