#!/bin/bash
# BL2D2 route B(ii) coefficient selection (FROZEN_CRITERIA.md section 3): the smallest C_s in 0.5 ... 16 with, at
# N = 3200 and every (row, f), sigma_B <= 150 and sigma_B(3200) <= 1.3 sigma_B(1600). One process at a time.
D=closure_2026_12_04/BL2D2_angular_growth_artefact_or_continuum
st() { until [ $(memory_pressure | tail -1 | tr -dc 0-9) -ge 20 ]; do sleep 60; done
       caffeinate -i nice -n 17 python3 -I -B $D/b1_gridmodes.py state "$@"; }
chk() { python3 -I -c "
import json,sys
P={}
for l in open('$D/b1_parts.jsonl'):
    o=json.loads(l); P[(o['row'],o['N'],o['f'],o['Cs'])]=o['sigma']
C=float(sys.argv[1]); N=int(sys.argv[2]); bad=[]
for r in ('form_b0.8','form_b0.4','m6'):
    for f in (0.25,0.5,0.75):
        s=P.get((r,3200,f,C))
        if s is None: continue
        if s>150: bad.append((r,f,'sigma',round(s,1)))
        if N==1600:
            s1=P.get((r,1600,f,C))
            if s1 is not None and s>1.3*max(s1,1e-9) and s>0: bad.append((r,f,'ratio',round(s/s1,2)))
print('BAD' if bad else 'OK', bad)
sys.exit(1 if bad else 0)" "$@"; }
CHOSEN=none
for C in 0.5 1 2 4 8 16; do
  ok=1
  for R in form_b0.8 form_b0.4 m6; do for F in 0.25 0.5 0.75; do
    st $R 3200 $F $C; chk $C 3200 >/dev/null || { ok=0; break 2; }
  done; done
  if [ $ok = 1 ]; then
    for R in form_b0.8 form_b0.4 m6; do for F in 0.25 0.5 0.75; do st $R 1600 $F $C; done; done
    chk $C 1600 && { CHOSEN=$C; break; }
  fi
  echo "C_s = $C fails: $(chk $C 1600)"
done
echo "CHOSEN C_s = $CHOSEN" | tee $D/cs_chosen.txt
