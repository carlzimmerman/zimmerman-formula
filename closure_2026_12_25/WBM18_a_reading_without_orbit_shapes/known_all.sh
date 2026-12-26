#!/bin/bash
# all made-up skies with known answers behind the rules; five jobs at a time. Output known_all.out
cd "$(dirname "$0")"
( for k in 0 8 16 24; do for f in can alt; do echo "old $f main 8 $k"; done; done
  for c in published round long none f40 slow publ k27 mass size; do for f in can alt; do echo "old $f $c 8 0"; done; done
  for f in can alt; do echo "solved $f main 24 0"; echo "solved $f main 24 24"; echo "solved $f slow 24 0"; echo "solved $f publ 24 0"; done
  for k in 0 12; do for f in can alt; do echo "new $f main 12 $k"; done; done ) | xargs -P 5 -L 1 nice -n 8 python3 -B wbm18_known.py
