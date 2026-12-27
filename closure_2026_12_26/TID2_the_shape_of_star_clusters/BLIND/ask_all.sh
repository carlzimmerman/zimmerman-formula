#!/bin/sh
# usage: ask_all.sh part (0 to 3)
cd "$(dirname "$0")" && nice -n 8 python3 -B -W ignore ask.py $(cat jobs_$1.txt) > OUT_ask_$1.txt 2>&1
