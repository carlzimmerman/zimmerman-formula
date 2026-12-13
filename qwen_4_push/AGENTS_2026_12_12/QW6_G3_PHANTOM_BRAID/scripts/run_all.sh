#!/bin/sh
# QW6_G3_PHANTOM_BRAID — regenerate every capture in order.
# Run from the repository root:  sh qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/scripts/run_all.sh <empty folder outside the repo>
set -e
L=qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID
python3 -B "$L/scripts/kgb_derive.py"
python3 -B "$L/scripts/kgb_construct.py"
python3 -B "$L/scripts/collapse.py"
python3 -B "$L/scripts/check.py"
MUTATE=t1 python3 -B "$L/scripts/check.py" > "$L/twins/twin_t1.out" 2>&1 || true
MUTATE=t2 python3 -B "$L/scripts/check.py" > "$L/twins/twin_t2.out" 2>&1 || true
MUTATE=t3 python3 -B "$L/scripts/check.py" > "$L/twins/twin_t3.out" 2>&1 || true
MUTATE=t4 python3 -B "$L/scripts/check.py" > "$L/twins/twin_t4.out" 2>&1 || true
python3 -B "$L/build_qw6.py" "$1"
python3 -B "$L/scripts/assemble.py"
echo "QW6_G3_PHANTOM_BRAID CAPTURES OK"

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
