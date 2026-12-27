#!/bin/bash
# WBM25: check C1 failed with 16 + 16 skies; 64 more of the main world (4 at once), then its readings again.
cd "$(dirname "$0")" || exit 1
for f in can alt; do for z in N R U; do for a in 32 40 48 56 64 72 80 88; do echo "colours $z $f $a $((a+8))"; done; done; done | xargs -P 5 -L 1 python3 -B wbm25_world.py sky
for f in can alt; do for z in N R U; do for c in all p20 p20ruwe; do echo "$z $f $c"; done; done; done | xargs -P 5 -L 1 python3 -B wbm25_read.py values colours
echo "queue25b done"
