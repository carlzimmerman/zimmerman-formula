#!/bin/bash
# full rerun; the tables take most of the time (3 processes); "make" draws new hidden values, so the mocks differ from run to run
cd "$(dirname "$0")"
run(){ o=$1; shift; python3 -W ignore "$@" > $o 2>&1; echo "exit $?" >> $o; }
run sho23_solver_test.out sho23_solver_test.py; run sho23_solver_test_MUTATE.out sho23_solver_test.py MUTATE
run sho23_field.out sho23_field.py; run sho23_fit.out sho23_fit.py
run sho23_mocks_make.out sho23_mocks.py make; run sho23_mocks_analyse.out sho23_mocks.py analyse; run sho23_mocks_analyse_MUTATE.out sho23_mocks.py MUTATE analyse
run sho23_mocks.out sho23_mocks.py open; run sho23_mocks_MUTATE.out sho23_mocks.py MUTATE open
run sho23.out sho23.py; run sho23_MUTATE.out sho23.py MUTATE
