#!/bin/sh
# SR_KAPPA -- reproduce every number in REPORT.md, in order.
# Total: ~6 min.  No network.  Writes only inside this folder.
set -e
cd "$(dirname "$0")"

echo "== 1/5 exhaustive enumeration, canonical b1, C <= 7 (77 s, 3.9 GB) =="
python3 sr_kappa_enum.py --cmax 7 --out enum_cmax7.json

echo "== 2/5 the same on the alt footing's b1, C <= 6 (5 s) =="
python3 sr_kappa_enum.py --cmax 6 --b1 0.11936309167151256 \
        --out enum_cmax6_b1alt.json --no-null

echo "== 3/5 grammar size and Monte-Carlo numerology floor (35 s) =="
python3 sr_kappa_sample.py 12 200000

echo "== 4/5 PySR, both runs (~5 min; needs the Julia backend) =="
python3 sr_kappa_pysr.py

echo "== 5/5 classification, independence, footings, best 20 -> numbers.json =="
python3 sr_kappa_analyze.py

echo "== verify every number the report quotes =="
python3 verify_numbers.py
