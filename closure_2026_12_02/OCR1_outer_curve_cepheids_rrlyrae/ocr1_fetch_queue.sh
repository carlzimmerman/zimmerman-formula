#!/bin/bash
# OCR1 fetch queue: the six narrow ESA TAP queries, one at a time; 11-minute back-off on HTTP 429.
# Usage (from the repository root): bash closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/ocr1_fetch_queue.sh OUTDIR
# OUTDIR must lie outside the repository. Logged-in use (owner only): DP9 folder on PYTHONPATH and DR4_GAIA_CREDENTIALS
# set in the owner's own shell; this script never reads or prints a credential. Skips any output already on disk.
OUT=${1:?OUTDIR}
F=closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/ocr1_fetch.py
BHB=_external_data/desi_dr1_mws_bhb_v1.0/MWS_BHB.fits
mkdir -p "$OUT"
for job in "schema:ocr1_schema.csv" "cep dr3:ocr1_cep_dr3.csv" "rrl dr3:ocr1_rrl_dr3.csv" "cep dr4:ocr1_cep_dr4.csv" "rrl dr4:ocr1_rrl_dr4.csv" "xm $BHB:ocr1_xm.csv"; do
  args=${job%%:*}; file=${job##*:}
  [ -s "$OUT/$file" ] && { echo "have $file"; continue; }
  nf=0
  while true; do
    date; python3 -B $F $args "$OUT"; rc=$?
    [ $rc -eq 0 ] && break
    if [ $rc -eq 3 ]; then echo "429: waiting 11 min"; sleep 660; continue; fi
    nf=$((nf+1)); [ $nf -ge 2 ] && { echo "GIVING UP on $args"; break; }
    echo "failed rc $rc: waiting 11 min"; sleep 660
  done
done
echo ALL DONE
