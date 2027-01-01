#!/bin/sh
# ECS2: runs the tests of this folder (signs and constants only). One process, about a minute. No network, no data.
cd "$(dirname "$0")" || exit 1
nice -n 10 python3 -B ecs2_tests.py > ecs2_tests.out 2>&1
nice -n 10 python3 -B ecs2_tests.py --sabotage > ecs2_sabotage.out 2>&1
grep -c '^ok' ecs2_tests.out
grep '^MISS' ecs2_tests.out && echo "a test missed"
grep '^MISS' ecs2_sabotage.out || echo "the sabotage was not seen"
tail -1 ecs2_tests.out
