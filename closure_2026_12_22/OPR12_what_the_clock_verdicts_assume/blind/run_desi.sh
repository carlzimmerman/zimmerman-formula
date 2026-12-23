#!/bin/bash
# DESI's tables and the ratios again with the corrected star masses (the first pass read the uncorrected catalogue: see README)
cd "$(dirname "$0")"
nice -n 5 python3 -B - <<'P'
from b0 import *
import b3_skies
for r, o in enumerate(b3_skies.DR): np.savez(BIG + f"/desi_{r}.npz", **M.desi(**o))
P
nice -n 5 python3 -B b6_ratio.py ASIS
( nice -n 5 python3 -B b6_ratio.py OUT; nice -n 5 python3 -B b6_ratio.py HALF ) &
( nice -n 5 python3 -B b6_ratio.py FAST; nice -n 5 python3 -B b6_ratio.py STRIP ) &
wait
echo ratios done
