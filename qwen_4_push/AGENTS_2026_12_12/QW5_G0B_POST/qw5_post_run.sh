#!/bin/bash
# QW5_G0B_POST runner: the 2400-shell S-cos device through the frozen arms.
# Usage: ./qw5_post_run.sh <stage>   with stage in base | ms | msw | p | all
# Stage base = the frozen null arm (control C1 + the frozen benchmark);
# ms = the multi-stream continuation (S1 + S2 wall off), the primary arm;
# msw = rank charge with the wall kept (isolates the charge bookkeeping);
# p = frozen force + the QW5 pressure channel at 10x the QW5 critical value.
# Six runs at a time, nice 19. Adopts nothing; changes no gate word.
cd "$(dirname "$0")" || exit 1
mkdir -p _scratch
PY="nice -n 19 python3 -I -B"
run_stage () {
  case "$1" in
    base)
      printf '%s\n' "B canonical 9" "B alt 9" "B canonical 10.45" "B alt 10.45" \
                    "B canonical 11.5" "B alt 11.5" "B canonical 10.75" "B alt 10.75" ;;
    ms)
      printf '%s\n' "MS canonical 9" "MS alt 9" "MS canonical 10.45" "MS alt 10.45" \
                    "MS canonical 11.5" "MS alt 11.5" "MS canonical 10.75" "MS alt 10.75" ;;
    msw)
      printf '%s\n' "MSW canonical 9" "MSW alt 9" "MSW canonical 10.45" "MSW alt 10.45" \
                    "MSW canonical 11.5" "MSW alt 11.5" ;;
    p)
      printf '%s\n' "P10 canonical 9" "P10 alt 9" "P10 canonical 10.45" "P10 alt 10.45" \
                    "P10 canonical 11.5" "P10 alt 11.5" ;;
  esac
}
if [ "$1" = "all" ]; then
  for s in base ms msw p; do run_stage "$s"; done
else
  run_stage "$1"
fi | xargs -P 4 -L 1 sh -c "$PY qw5_post_engine.py \$0 \$@ >> _scratch/log_$1.out 2>&1"

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
