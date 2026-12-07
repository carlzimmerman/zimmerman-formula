#!/bin/bash
# MWC1: every tag, tab then g12, 3 at a time, niced. Logs in logs/.
cd "$(dirname "$0")"; mkdir -p logs
TAGS=$(python3 -c "import json;print(' '.join(json.load(open('mwc1_inputs.json'))['census']))")
one() { t=$1; nice -n 15 python3 -B mwc1_run.py tab "$t" > "logs/tab_$t.txt" 2>&1; a=$?
        nice -n 15 python3 -B mwc1_run.py g12 "$t" > "logs/g12_$t.txt" 2>&1; echo "$t tab $a g12 $?"; }
export -f one
printf '%s\n' $TAGS | xargs -P 3 -I{} bash -c 'one {}' > logs/run_all.txt
echo ALL DONE >> logs/run_all.txt
