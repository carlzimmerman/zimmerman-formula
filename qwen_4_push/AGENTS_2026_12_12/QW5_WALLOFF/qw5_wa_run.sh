#!/bin/bash
# QW5_WALLOFF / qw5_wa_run.sh
#
# Drives the frozen device through this lane's own insertion engine for every arm and
# mass cell of FROZEN_CRITERIA.md section 4. The barrier arms (EB, EBQ, EBK) run with
# the declared guard bracket WA_RMIN=1e-9 kpc (DEPARTURES D2): the inherited
# QW5_G0B_POST stop `r_min < 1e-3 kpc` is a numerical guard that sits *inside* the
# action's admissible branch at log M_b = 9 (the barrier's turning point of the
# stopping shell is 9.8e-4 kpc < 1e-3), so it must be relaxed for the barrier to be
# observed; MS/MSD/EBC keep the inherited guard exactly, and the device-wall arms
# (B, EBF) never approach it.
#
#   ./qw5_wa_run.sh m9        # B MS MSD EB EBQ EBK EBF EBC, both footings
#   ./qw5_wa_run.sh heavy     # EB at 10.45 and 11.5, both footings
#   ./qw5_wa_run.sh all       # both batches
#
# Writes one log per run to _scratch/log_<arm>_<footing>_M<logMb>.out.
# Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

set -u
cd "$(dirname "$0")"
mkdir -p _scratch

launch () {
  arm="$1"; ft="$2"; M="$3"
  case "$arm" in
    EB|EBQ|EBK) rmin="1e-9" ;;
    *)          rmin="1e-3" ;;
  esac
  WA_RMIN="$rmin" python3 -B qw5_wa_engine.py "$arm" "$ft" "$M" \
      > "_scratch/log_${arm}_${ft}_M${M}.out" 2>&1 &
}

batch_m9 () {
  for ft in canonical alt; do
    for arm in B MS MSD EB EBQ EBK EBF EBC; do
      launch "$arm" "$ft" 9
    done
  done
}

batch_heavy () {
  for ft in canonical alt; do
    for M in 10.45 11.5; do
      launch EB "$ft" "$M"
    done
  done
}

case "${1:-all}" in
  m9)    batch_m9; wait ;;
  heavy) batch_heavy; wait ;;
  all)   batch_m9; batch_heavy; wait ;;
  *) echo "usage: $0 [m9|heavy|all]"; exit 1 ;;
esac
echo "QW5_WALLOFF driver done: ${1:-all}"
echo "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
