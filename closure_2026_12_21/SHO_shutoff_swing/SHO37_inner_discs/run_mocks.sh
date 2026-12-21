#!/bin/bash
# second pass: planned mocks with the corrected published-type estimator, a fresh sealed set with the noise of the real curves, and the mutation
cd "$(dirname "$0")"
run(){ o=$1; shift; python3 -W ignore "$@" > $o 2>&1; echo "exit $?" >> $o; }
run s37_mocks_analyse.out s37_mocks.py analyse; run s37_mocks.out s37_mocks.py open
run s37_mocks_wide_make.out s37_mocks.py wide make; run s37_mocks_wide_analyse.out s37_mocks.py wide analyse; run s37_mocks_wide.out s37_mocks.py wide open
run s37_mocks_analyse_MUTATE.out s37_mocks.py MUTATE analyse; run s37_mocks_MUTATE.out s37_mocks.py MUTATE open
