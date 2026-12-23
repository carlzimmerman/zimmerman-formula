#!/bin/bash
# MFG1: long wake runs, two at a time. Columns: MS RE NS WORLD FOOT mass r0 ecc gyr extra...
cd "$(dirname "$0")"; export MFG_CACHE="${MFG_CACHE:-/tmp}"
run() { read -r MS RE NS rest <<< "$1"; MS=$MS RE=$RE NS=$NS python3 -W ignore -B mfg_wake.py $rest 2>&1 | grep -v Warn; }
export -f run; grep -v '^#' "$1" | grep -v '^$' | xargs -P 2 -I{} bash -c 'run "{}"'
