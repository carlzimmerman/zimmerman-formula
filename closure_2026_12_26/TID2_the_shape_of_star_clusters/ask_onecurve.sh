#!/bin/bash
# tid2_onecurve.py: the curves first, then all tables, then made-up skies and the real shapes; four processes side by side
cd "$(dirname "$0")"
P="nice -n 5 python3 -B -W ignore tid2_onecurve.py"
for k in "one newton" "one canonical" "four newton" "four canonical"; do echo "ask $k far 0 2360"; done | xargs -P 4 -L 1 $P > /dev/null
for k in "one newton" "one canonical" "four newton" "four canonical"; do for w in far edge; do for p in 0 1 2 3; do echo "ask $k $w $p 4"; done; done; done | xargs -P 4 -L 1 $P
for s in "tide 1" "tide 2" "tide 3" "tide-edge 1" "tide-edge 2" "flat 1" "flat 2" "flat-edge 1" "law 1" "law 2"; do echo "sky $s"; done | xargs -P 4 -L 1 $P > tid2_onecurve_skies.out
$P real > tid2_onecurve_real.out
echo DONE
