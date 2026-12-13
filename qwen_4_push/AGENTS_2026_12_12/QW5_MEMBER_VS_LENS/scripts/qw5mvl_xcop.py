#!/usr/bin/env python3
"""QW5_MEMBER_VS_LENS  P5 - the X-COP R500 line.

Per cluster of the record's 12 X-COP points (MMR1, ee2666f778) and per cell/footing: the member's total mass
inside R500, M_member(<R500) = M_b (1 + Q_member(u_500)), u_500 = R500/r_M(M_b); the data's mass
M_obs = R_obs M_b (1 + Mph(u_500)) (MMR1's R = M_obs/M_B with M_B the law's mass); and
R_member = M_obs/M_member.  Frozen classification: MATCH iff |R_member - R|/R <= 0.10 against the record's
frozen median R, GAP otherwise.  Because MMR1's R is itself data/theory (R = 1 would be a data match), the
standing against R = 1 is printed beside it.

This is a PORT: the member is solved at log10 M_b = 10.75, the clusters are at 13.66-14.17, and the record's
own machinery has no cluster cell (RGK1's grid ends at 13.0; the compensated table ends at 11.3).  The port's
direction is stated: the member's charge never exceeds the record's charge by more than the measured inner
overdensity (max Q/Mph from the six cells), and the record's charge at u_500 < xset IS the law Mph, which
is already short of the data; so no member of this construction closes the gap.  The exact cluster-mass
member is OPEN.

Writes QW5MVL_xcop.out and QW5MVL_xcop.json.

Run: python3 -B scripts/qw5mvl_xcop.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import resource
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(HERE))
import qw5mvl_common as K  # noqa: E402

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


FROZEN_R = {'canonical': 1.6448, 'alt': 1.5153}
P('=' * 110)
P('QW5_MEMBER_VS_LENS  P5: the member at the X-COP R500 line (port; frozen rule applied as written)')
P('=' * 110)
P('data: MMR1 (ee2666f778) 12 X-COP clusters; R = M_obs/M_B, M_B = the law mass M_b (1 + Mph(u_500));')
P('      frozen medians R = %.4f canonical / %.4f alt; the A1 line inside R500 = 5.07e13 Msun uses M_req = (R-1) M_b.'
  % (FROZEN_R['canonical'], FROZEN_R['alt']))
P('member: six cells at log10 M_b = 10.75 (committed profile); PORTED in u = R/r_M(M_b) - the member is not')
P('      solved at cluster mass (RGK1 grid ends at log10 M_b = 13.0, the compensated table at 11.3).')
P('classification (frozen): MATCH iff |R_member - R|/R <= 0.10, GAP otherwise.')
P('')
P5 = {}
MREQ = {}
for f in K.FOOTINGS:
    m6 = K.member_stored('c', f)
    rows = K.xcop_rows(f)
    P('-' * 110)
    P('%-10s cell %s   x_ta(10.75) = %.4f   r_M(10.75) = %.4f kpc' % (f, m6['variant'], m6['x_ta'], m6['rM'] / K.KPC))
    P('    %-9s %-7s %-7s %-8s %-9s %-9s %-9s %-8s %-8s %-8s %-8s'
      % ('cluster', 'R500', 'u_500', 'u_500/u_h', 'Q_mem', 'Mph', 'M_mem/Mb', 'M_obs/Mb', 'R_member', 'R_data', 'Mreq/Mb'))
    Rs = []
    mreqs = []
    for p in rows:
        Mb = float(p['Mb_tot'])
        rM = K.r_M(Mb, f)
        u = float(p['r_kpc']) / (rM / K.KPC)
        Qm = float(m6['Q'](np.array([u]))[0])
        mph = float(K.Mph(u))
        Mmem = 1.0 + Qm
        Mobs = float(p['R']) * (1.0 + mph)
        Rmem = Mobs / Mmem
        # the record's exact turnaround scaling: x_ta(M) = x_ta(10.75) (M/M_10.75)^(-1/6)  (MMR1 K rt)
        x_ta_M = m6['x_ta'] * (Mb / m6['Mb']) ** (-1.0 / 6.0)
        uh = 0.12 * x_ta_M
        Rs.append(Rmem)
        mreqs.append(float(p['R']) - 1.0)
        P('    %-9s %-7.3f %-7.3f %-8.3f %-9.4f %-9.4f %-9.4f %-8.3f %-9.4f %-8.4f %-8.4f'
          % (p['name'], float(p['r_kpc']) / 1e3, u, u / uh, Qm, mph, Mmem, Mobs, Rmem, float(p['R']),
             float(p['R']) - 1.0))
    med = float(np.median(Rs))
    rel = abs(med - FROZEN_R[f]) / FROZEN_R[f]
    word = 'MATCH' if rel <= 0.10 else 'GAP'
    P('    median R_member = %.4f vs frozen R = %.4f (rel %.4f, threshold 0.10) -> %s'
      % (med, FROZEN_R[f], rel, word))
    P('    median R_member / R_data = %.4f ; the member is short of the data by this ratio (R = 1 is a data match)'
      % (med / FROZEN_R[f]))
    P('    median M_req/M_b = %.4f ; median M_req = %.4e Msun (A1 convention; the A1 line is 5.07e13)'
      % (float(np.median(mreqs)), float(np.median(mreqs)) * float(np.median([p['Mb_tot'] for p in rows]))))
    P5[f] = dict(median_R_member=med, frozen_R=FROZEN_R[f], rel=rel, word=word,
                 median_R_over_data=med / FROZEN_R[f],
                 median_Mreq_over_Mb=float(np.median(mreqs)),
                 median_Mreq_Msun=float(np.median(mreqs)) * float(np.median([p['Mb_tot'] for p in rows])),
                 per_cluster=[dict(name=p['name'], R500_kpc=float(p['r_kpc']), Mb=float(p['Mb_tot']),
                                   R_data=float(p['R']),
                                   u_500=float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC),
                                   Q_member=float(m6['Q'](np.array([float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC)]))[0]),
                                   Mph=float(K.Mph(float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC))),
                                   M_member_over_Mb=1.0 + float(m6['Q'](np.array([float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC)]))[0]),
                                   M_obs_over_Mb=float(p['R']) * (1.0 + float(K.Mph(float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC)))),
                                   R_member=(float(p['R']) * (1.0 + float(K.Mph(float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC)))))
                                            / (1.0 + float(m6['Q'](np.array([float(p['r_kpc']) / (K.r_M(float(p['Mb_tot']), f) / K.KPC)]))[0])))
                              for p in rows])
P('')

# ------------------------------------------------------------------ port-independent part
P('-' * 110)
P('P5  the port-independent part: what no member of this construction can do at R500')
P('    (1) for every cluster u_500 < xset, so the record charge the member must match is Mph (the law branch);')
P('        the member\'s inner polynomial exceeds Mph by at most the measured max below, so the member\'s dark')
P('        mass at R500 is at most (1 + that excess) x the law\'s, while the data need R_obs x the law\'s with')
P('        R_obs = 1.6448 / 1.5153 > 1.  Hence the member cannot close the X-COP shortfall in any port.')
qmax = 0.0
for key in K.KEYS:
    m = K.member_stored(*key.split('|'))
    uu = np.geomspace(1e-6, m['u1'], 3000)
    qmax = max(qmax, float(np.max(m['Q'](uu) / K.Mph(uu))))
qmax = max(1.0, qmax)
P('    max Q_member/Mph on (0, 0.12 x_ta] over the six cells, max(1, .) = %.4f (the largest inner overdensity;'
  ' at 0.12 x_ta it is the record\'s own charge M3, which is above the pure law by this factor)' % qmax)
for f in K.FOOTINGS:
    m6 = K.member_stored('c', f)
    rows = K.xcop_rows(f)
    uhs, u500s, xset = [], [], float(m6['p']['xset'])
    for p in rows:
        Mb = float(p['Mb_tot'])
        u = float(p['r_kpc']) / (K.r_M(Mb, f) / K.KPC)
        x_ta_M = m6['x_ta'] * (Mb / m6['Mb']) ** (-1.0 / 6.0)
        uhs.append(0.12 * x_ta_M)
        u500s.append(u)
    uhs = np.array(uhs)
    u500s = np.array(u500s)
    P('    %-10s u_500 = %.4f - %.4f ; x_ta(M_cluster) = %.2f - %.2f ; u_h = 0.12 x_ta = %.3f - %.3f ;'
      ' u_500/u_h = %.3f - %.3f (inside the hole: %s)'
      % (f, u500s.min(), u500s.max(), (uhs / 0.12).min(), (uhs / 0.12).max(), uhs.min(), uhs.max(),
         (u500s / uhs).min(), (u500s / uhs).max(), 'yes' if np.all(u500s < uhs) else 'NO'))
    P('               u_500/xset(10.75) = %.3f - %.3f (xset = %.4f; at log M_b = 11.3 xset = %.4f): the record'
      ' charge is its law branch at R500 while xset > u_500'
      % (u500s.min() / xset, u500s.max() / xset, xset, float(K.node('c', f, 11.3, 0.3)[0]['xset'])))
    mphm = float(np.median([K.Mph(u) for u in u500s]))
    rbest = float(np.median([p['R'] for p in rows])) * (1.0 + mphm) / (1.0 + qmax * mphm)
    P('               the best case for the member: Q <= %.2f Mph -> M_member <= (1 + %.2f Mph) M_b ->'
      ' R_member >= R_obs (1+Mph)/(1+%.2f Mph) = %.4f (Mph median %.4f)' % (qmax, qmax, qmax, rbest, mphm))
P('')
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
P('=' * 110)
P('SUMMARY  P5: %s' % ' '.join('%s->%s (R_member %.4f)' % (f, v['word'], v['median_R_member']) for f, v in P5.items()))
P('run %.1f s ; peak RSS %.1f MB' % (time.time() - T0, rss_mb))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

OUT = dict(lane='QW5_MEMBER_VS_LENS', part='xcop', wave='2026-12-12', frozen_R=FROZEN_R,
           qmax_inner_overdensity=qmax, P5=P5,
           note='PORT: the member is solved at log10 M_b = 10.75; no cluster-mass member exists in the record'
                ' machinery (RGK1 grid ends at 13.0, compensated table at 11.3). Information only; adopts'
                ' nothing; changes no gate word.')
(LANE / 'QW5MVL_xcop.json').write_text(json.dumps(OUT, indent=1, default=float) + '\n')
(LANE / 'QW5MVL_XCOP.out').write_text('\n'.join(LOG) + '\n')
print('written QW5MVL_xcop.json and QW5MVL_XCOP.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
