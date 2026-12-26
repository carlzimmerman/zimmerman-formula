#!/bin/bash
# what one hidden star does, for each set, kind and footing; four jobs at a time
cd "$(dirname "$0")"
for s in "$@"; do for k in published slow; do for f in can alt; do echo "$s $k $f"; done; done; done | xargs -P 4 -L 1 nice -n 8 python3 -B wbm18_prep.py
