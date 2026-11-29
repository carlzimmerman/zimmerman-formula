#!/bin/bash
# SKE1 chained stages (frozen rules; each stage resumes from results.jsonl)
cd "$(dirname "$0")"
date -u +"start %Y-%m-%dT%H:%M:%SZ"
nice -n 19 python3 -I -B ske1_engine.py s1x --workers 12 > ske1_s1x.out 2>&1 || exit 5
nice -n 19 python3 -I -B ske1_engine.py s1 --workers 12 > ske1_s1.out 2>&1 || exit 1
nice -n 19 python3 -I -B ske1_engine.py s2 --workers 12 > ske1_s2.out 2>&1 || exit 2
nice -n 19 python3 -I -B ske1_engine.py s3 --workers 12 > ske1_s3.out 2>&1 || exit 3
nice -n 19 python3 -I -B ske1_engine.py report > ske1_report_stdout.out 2>&1 || exit 4
date -u +"end %Y-%m-%dT%H:%M:%SZ"
