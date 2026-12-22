#!/bin/bash
# all runs of step 1, three at a time
cd "$(dirname "$0")"
(for a in "canonical 0 384 main" "alt 0 384 main" "alt 0 256 main"; do echo $a; done
for f in canonical alt; do for n in 8 10; do echo "$f $n 192 main"; done; echo "$f 0 192 main"; for s in small member scatter; do echo "$f 0 256 $s"; done; done
echo "canonical 10 128 main"; for f in canonical alt; do for n in 8 10; do for s in member small main; do echo "$f $n 256 $s"; done; done; done; echo "canonical 10 384 member"; echo "canonical 0 384 member"; echo "canonical 10 384 main") | xargs -P 3 -L 1 python3 -B syn12_field.py
