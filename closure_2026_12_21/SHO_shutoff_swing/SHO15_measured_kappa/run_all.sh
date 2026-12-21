#!/bin/bash
# full rerun, about 3 minutes; sho15_fit_firstrun.json and sho15_mocks_firstrun.out are the planned version (DEPARTURES.md, item 1)
cd "$(dirname "$0")"
run(){ o=$1; shift; python3 -W ignore "$@" > $o 2>&1; echo "exit $?" >> $o; }
python3 -W ignore sho15_fit.py
run sho15_mocks.out sho15_mocks.py; run sho15_mocks_MUTATE.out sho15_mocks.py --mutate
run sho15_old.out sho15_old.py; run sho15.out sho15.py; run sho15_MUTATE.out sho15.py --mutate
