#!/usr/bin/env python3
"""SR_SCREEN -- control: the brief's literal 'Pal 4 <= 0.02' is the P4R1 corner reading.

ALT1 has two Pal 4 readings (ALT1_CRITERIA section 5):
  G6   central: P4 is NEWTON -> S >= 0.98   (reading a; the hard one; the only
       known 5/5 object, HALI2's 4-parameter band-pass, lives here)
  P4R1 corner : P4 is LAW    -> S <= 0.02   (reading b; what the WAVE5 brief's
       literal anchor line 'Pal 4 <= 0.02' describes)

Under (b) the required state sequence in log T is 1,0,0,0,0 -- monotone -- so a
two-parameter logistic already passes.  This script records that, so the lane's
question cannot be read as the trivial one: the search in the brief is about (a).
"""
import json
import os

import numpy as np

import screen_lib as S
from anchor_bands import anchor_bands

HERE = os.path.dirname(os.path.abspath(__file__))


def f2(u, g, p):
    U = np.asarray(u, float) + 25.0 + 0.0 * np.asarray(g, float)
    return S.sig(p[0] * (U - p[1]))


def score(foot, p4_state, p):
    rows = []
    for a in anchor_bands(foot, p4_state):
        uu = np.linspace(a['ulo'], a['uhi'], 4001)
        gg = np.linspace(a['glo'], a['ghi'], 41) if a['ghi'] > a['glo'] else np.array([a['glo']])
        Sm = f2(uu[:, None], gg[None, :], p)
        Sm = np.broadcast_to(Sm, (len(uu), len(gg)))
        rows.append((a['name'], a['state'], float(Sm.min()), float(Sm.max())))
    ok = sum(1 for n, st, lo, hi in rows
             if (max(0.0, 0.98 - lo) if st == 1 else max(0.0, hi - 0.02)) <= 1e-12)
    viol = sum((max(0.0, 0.98 - lo) if st == 1 else max(0.0, hi - 0.02)) for n, st, lo, hi in rows)
    return dict(n_ok=ok, violation=viol,
                bands={n: [round(lo, 6), round(hi, 6)] for n, st, lo, hi in rows})


def main():
    p = [1.5, 5.0]          # A = 1.5 per dex, U0 = 5.0  (log10 T0 = -20.0)
    out = dict(expr='S = sigmoid(A*(U-U0))', A=p[0], U0=p[1], log10T0=p[1] - 25.0, npar=2,
               reading_G6=dict(canonical=score('canonical', 1, p), alt=score('alt', 1, p)),
               reading_P4R1=dict(canonical=score('canonical', 0, p), alt=score('alt', 0, p)),
               width_dex=2 * np.log(49.0) / (p[0] * np.log(10.0)),
               note='the P4R1 corner (P4 = LAW) is monotone in log T and is passed by this '
                    '2-parameter logistic; the G6 central reading (P4 = NEWTON) is not. The lane '
                    'searches the G6 reading; the brief\'s literal "Pal 4 <= 0.02" is P4R1.')
    json.dump(out, open(os.path.join(HERE, 'probe_p4r1.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
