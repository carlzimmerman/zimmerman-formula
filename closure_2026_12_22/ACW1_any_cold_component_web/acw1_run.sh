#!/bin/bash
# ACW1: ./acw1_run.sh box | least | bins [jobs at once]; ACW1_OUT, TTG1_SCRATCH must be set. Finished cases are not made again; a case that is running (lock_*) is left alone.
cd "$(dirname "$0")"
one() { f="$ACW1_OUT/done_$1_$2_$3_$4"; l="$ACW1_OUT/lock_$1_$2_$3_$4"; [ -f "$f" ] && return; mkdir "$l" 2>/dev/null || return; p=$1; [ $1 = bins ] && p=least; python3 -B acw1_$p.py $2 $3 128 256 $4 $5 > "$ACW1_OUT/log_$1_$2_$3_$4.txt" 2>&1 && touch "$f"; rmdir "$l"; }
export -f one; if [ "$1" = bins ]; then printf '%s\n' "off 50 1 bins" "off 250 1 bins" "off 50 2 bins" "off 250 2 bins"; else printf '%s\n' "off 50 1" "off 250 1" "off 50 2" "off 250 2" "canonical 50 1" "alt 50 1" "canonical 250 1" "alt 250 1" "canonical 50 2" "alt 50 2" "canonical 250 2" "alt 250 2"; fi | xargs -P ${2:-3} -L 1 bash -c 'one '$1' "$@"' x
