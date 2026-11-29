#!/bin/bash
cd "$(dirname "$0")"
nice -n 19 python3 -I -B ske1_engine.py s1 --workers 8 > frw1_s1.out 2>&1 || exit 1
nice -n 19 python3 -I -B ske1_engine.py s1b --workers 8 > frw1_s1b.out 2>&1 || exit 5
nice -n 19 python3 -I -B ske1_engine.py s2 --workers 8 > frw1_s2.out 2>&1 || exit 2
nice -n 19 python3 -I -B ske1_engine.py s3 --workers 8 > frw1_s3.out 2>&1 || exit 3
nice -n 19 python3 -I -B ske1_engine.py report > frw1_report_stdout.out 2>&1 || exit 4
