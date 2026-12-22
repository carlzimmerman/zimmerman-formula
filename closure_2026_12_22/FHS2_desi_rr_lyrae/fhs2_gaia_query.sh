#!/bin/bash
# FHS2: Gaia DR4 rows at the positions of DESI's far RR Lyrae. Anonymous read-only queries to the public Gaia archive, ten positions each. Writes data/gaia_dr4_dr.csv.
cd "$(dirname "$0")" || exit 1
T="https://gea.esac.esa.int/tap-server/tap/sync"; UA="Mozilla/5.0 (research reader)"; W=$(mktemp -d) || exit 1; mkdir -p data
python3 -B fhs2.py positions > "$W/pos" || exit 1; echo "$(wc -l < "$W/pos") positions"
C="source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr, ruwe"
split -l 10 "$W/pos" "$W/part_"; : > data/gaia_dr4_dr.csv; n=0
for p in "$W"/part_*; do
  Q=$(awk '{printf "%s1=CONTAINS(POINT(ra,dec),CIRCLE(%s,%s,0.0005))", (NR>1?" OR ":""), $1, $2}' "$p")
  curl -s --max-time 100 -A "$UA" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "QUERY=SELECT $C FROM gaiadr4.gaia_source WHERE $Q" "$T" > "$W/o"; n=$((n+1)); if [ $n -eq 1 ]; then cat "$W/o"; else tail -n +2 "$W/o"; fi >> data/gaia_dr4_dr.csv; sleep 2
done
echo "$(($(wc -l < data/gaia_dr4_dr.csv) - 1)) rows"; rm -r "$W"
