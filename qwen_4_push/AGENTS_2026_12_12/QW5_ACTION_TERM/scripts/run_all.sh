#!/bin/sh
# QW5_ACTION_TERM -- one command, every capture. Run from the repository root:
#     sh qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/scripts/run_all.sh
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
set -e
L=qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM
python3 -B $L/scripts/channels.py            > $L/channels.out
python3 -B $L/scripts/targets.py             > $L/targets.out
python3 -B $L/scripts/minterm.py             > $L/minterm.out
python3 -B $L/scripts/assemble.py            > $L/assemble.out
python3 -B $L/scripts/check.py               > $L/check.out  || { cat $L/check.out; exit 1; }
python3 -B $L/twins/make_twins.py            > $L/twins_make.out
python3 -B $L/twins/run_twins.py             > $L/twins.out   || { cat $L/twins.out; exit 1; }
python3 -B $L/twins/controls/run_controls.py > $L/controls.out || { cat $L/controls.out; exit 1; }
echo "QW5_ACTION_TERM CAPTURES OK"
echo "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
