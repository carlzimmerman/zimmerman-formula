#!/bin/bash
# SKE1 chain after A3: let the running k = 1 arm (pid passed as $1) finish, then eq arm, frozen S1, S2, S3, report
cd "$(dirname "$0")"
while kill -0 "$1" 2>/dev/null; do sleep 20; done
date -u +"chain2 start %Y-%m-%dT%H:%M:%SZ"
nice -n 19 python3 -I -B ske1_engine.py s1x --workers 12 > ske1_s1x_resume.out 2>&1 || exit 5
nice -n 19 python3 -I -B ske1_engine.py s1eq --workers 12 > ske1_s1eq.out 2>&1 || exit 6
nice -n 19 python3 -I -B ske1_engine.py s1 --workers 12 > ske1_s1.out 2>&1 || exit 1
nice -n 19 python3 -I -B ske1_engine.py s2 --workers 12 > ske1_s2.out 2>&1 || exit 2
nice -n 19 python3 -I -B ske1_engine.py s3 --workers 12 > ske1_s3.out 2>&1 || exit 3
nice -n 19 python3 -I -B ske1_engine.py report > ske1_report_stdout.out 2>&1 || exit 4
date -u +"end %Y-%m-%dT%H:%M:%SZ"
