#!/bin/bash
# made-up skies with known answers: known.sh SET NSKY SEED case case ...  Both footings; at most five at a time
cd "$(dirname "$0")"; s=$1; n=$2; k=$3; shift 3
for c in "$@"; do for f in can alt; do echo "$s $f $c $n $k"; done; done | xargs -P 5 -L 1 nice -n 8 python3 -B wbm18_known.py
