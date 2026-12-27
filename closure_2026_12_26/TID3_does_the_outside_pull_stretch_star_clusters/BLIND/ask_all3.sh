#!/bin/sh
# usage: ask_all3.sh part (0 to 3)
cd "$(dirname "$0")"
LIBSET=10 nice -n 8 python3 -B -W ignore ask_real.py $(cat jobs_$1.txt) > OUT_ask_$1.txt 2>&1
