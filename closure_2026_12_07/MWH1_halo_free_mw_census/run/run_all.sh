#!/bin/bash
# MWH1: every tag, tab then (rows for corners + N3, g12 for the rest), 3 at a time, niced. Logs in logs/.
cd "$(dirname "$0")"; mkdir -p logs
ROWS=" H1 H2 H3 N3 "
TAGS=$(python3 -c "import json;print(' '.join(json.load(open('mwh1_inputs.json'))['census']))")
one() { t=$1; st=g12; case " H1 H2 H3 N3 " in *" $t "*) st=rows;; esac
        nice -n 15 python3 -B mwh1_run.py tab "$t" > "logs/tab_$t.txt" 2>&1; a=$?
        nice -n 15 python3 -B mwh1_run.py $st "$t" > "logs/${st}_$t.txt" 2>&1; echo "$t tab $a $st $?"; }
export -f one
printf '%s\n' $TAGS | xargs -P 3 -I{} bash -c 'one {}' > logs/run_all.txt
echo ALL DONE >> logs/run_all.txt
