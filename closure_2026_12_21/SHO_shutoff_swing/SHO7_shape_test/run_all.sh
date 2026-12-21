#!/bin/bash
# full rerun; SHO7_TMP = any scratch folder for the bootstrap pieces
cd "$(dirname "$0")"
python3 sho7_mocks.py > sho7_mocks.out 2>&1; echo "exit $?" >> sho7_mocks.out
python3 sho7_mocks.py --mutate > sho7_mocks_MUTATE.out 2>&1; echo "exit $?" >> sho7_mocks_MUTATE.out
python3 sho7_fit.py > sho7_fit.out 2>&1; echo "exit $?" >> sho7_fit.out
python3 sho7.py > sho7.out 2>&1; echo "exit $?" >> sho7.out
python3 sho7.py --mutate > sho7_MUTATE.out 2>&1; echo "exit $?" >> sho7_MUTATE.out
python3 sho7_check.py > sho7_check.out 2>&1; echo "exit $?" >> sho7_check.out
