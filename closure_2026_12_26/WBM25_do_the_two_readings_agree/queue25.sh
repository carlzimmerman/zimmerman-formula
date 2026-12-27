#!/bin/bash
# WBM25: made-up skies (4 at once), then the two readings of each (4 at once). No real speed is read.
cd "$(dirname "$0")" || exit 1
{ for w in colours heavy; do for f in can alt; do for z in U R N; do for a in 0 8 16 24; do echo "$w $z $f $a $((a+8))"; done; done; done; done
  for w in signs flat none; do for z in U R N; do for a in 0 8 16; do echo "$w $z can $a $((a+8))"; done; done; done; } | xargs -P 4 -L 1 python3 -B wbm25_world.py sky
{ for w in colours heavy; do for f in can alt; do for z in U R N; do for c in all p20 p20ruwe; do echo "$w $z $f $c"; done; done; done; done
  for w in signs flat none; do for z in U R N; do echo "$w $z can all"; done; done; } | xargs -P 4 -L 1 python3 -B wbm25_read.py values
echo "queue25 done"
