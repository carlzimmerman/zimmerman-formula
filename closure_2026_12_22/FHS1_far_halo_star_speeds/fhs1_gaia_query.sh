#!/bin/bash
# FHS1, after the result: what does Gaia DR4 have at the positions of the 73 radial-speed stars, and which class does it give the 174 confirmed RR Lyrae?
# Anonymous read-only queries to the public Gaia archive, ten positions each. Writes data/gaia_dr4_rv73.csv and data/gaia_dr4_pm174.csv.
cd "$(dirname "$0")" || exit 1
T="https://gea.esac.esa.int/tap-server/tap/sync"; UA="Mozilla/5.0 (research reader)"; W=$(mktemp -d) || exit 1
python3 -I -B - "$W" <<'EOF'
import sys, os, csv
sys.path.insert(0, os.getcwd()); sys.dont_write_bytecode = True
import numpy as np; np.seterr(all="ignore")
import fhs1 as F
RAW = F.load_all(); S, P = F.rv_sample(RAW), F.pm_sample(RAW)
open(os.path.join(sys.argv[1], "pos"), "w").write("".join(f"{a:.6f} {d:.6f}\n" for a, d in zip(S["ra"], S["dec"])))
key = {(round(float(a), 7), round(float(d), 7)) for a, d in zip(P["ra"], P["dec"])}; ids = []
for x in csv.DictReader(open(F.F_RRL)):
    try: k = (round(float(x["ra"]), 7), round(float(x["dec"]), 7))
    except ValueError: continue
    if k in key: ids.append(x["source_id"])
open(os.path.join(sys.argv[1], "ids"), "w").write(",".join(ids))
EOF
C="source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr, ruwe, classprob_dsc_combmod_quasar, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_star"
ask() { curl -s --max-time 100 -A "$UA" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "QUERY=$1" "$T"; }
split -l 10 "$W/pos" "$W/part_"; : > data/gaia_dr4_rv73.csv; n=0
for p in "$W"/part_*; do
  Q=$(awk '{printf "%s1=CONTAINS(POINT(ra,dec),CIRCLE(%s,%s,0.0005))", (NR>1?" OR ":""), $1, $2}' "$p")
  ask "SELECT $C FROM gaiadr4.gaia_source WHERE $Q" > "$W/o"; n=$((n+1)); if [ $n -eq 1 ]; then cat "$W/o"; else tail -n +2 "$W/o"; fi >> data/gaia_dr4_rv73.csv; sleep 2
done
ask "SELECT source_id, phot_g_mean_mag, bp_rp, classprob_dsc_combmod_quasar, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_star, pmra, pmra_error, pmdec, pmdec_error, parallax, parallax_error FROM gaiadr4.gaia_source WHERE source_id IN ($(cat "$W/ids"))" > data/gaia_dr4_pm174.csv
wc -l data/gaia_dr4_rv73.csv data/gaia_dr4_pm174.csv; rm -r "$W"
