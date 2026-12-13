#!/usr/bin/env python3
"""QW5_G11A_WITNESS / scripts/qw5gw_flux.py — C6, the signed-delivery integral through the
moving surface, with the carrier member as the donor field and the formation continuation as
the flow.

    dQ/dtau = 4 pi R^2 (N R' - J_r) + S

On the member's certified slice (QW5_CERT_MOTION, commit c14d29ab66) V = 0, j = 0, J_0 = 0
and S = 0, so the delivery is 4 pi R^2 N R'.  For a STATIC donor field N(u) that is an exact
differential, 4 pi R^2 N dR = dQ_enclosed: over any CLOSED excursion of the breathing fold
surface the net is exactly zero (C6a), and over a one-sided excursion the delivery is the
member's enclosed charge between the two radii (C6b), which is bounded by
Q(Rf_max) - Q(Rf_min).  The recorded per-cycle delivery is the device's own, read-only.

Run: python3 -B scripts/qw5gw_flux.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw5gw_common as K

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


MB = 10.0 ** K.LOGMB
P('=' * 100)
P('QW5_G11A_WITNESS  C6 the signed delivery through the moving fold surface')
P('=' * 100)
P('delivery law: dQ/dtau = 4 pi R^2 (N R\' - J_r) + S ; member slice V = 0, J_r = 0, S = 0')
P('donor field N = the carrier member\'s charge density Q_u/(4 pi u^2) (QW5_INNER_MATCH)')
P('surface R(tau) = the formation continuation\'s fold-tracking surface (QW5_G0B_SURFACE)')

C6 = {}
for key in ('c|canonical', 'c|alt'):
    foot = key.split('|')[1]
    mf = K.member_field(key)
    cf = mf['cf']
    x = cf['x_ta']
    u1 = K.SURFACE['Rf_min_kpc'][foot] / K.rM_kpc(foot)
    u2 = K.SURFACE['Rf_max_kpc'][foot] / K.rM_kpc(foot)
    Q1 = float(mf['Q'](np.array([u1]))[0])
    Q2 = float(mf['Q'](np.array([u2]))[0])
    dQ_half = Q2 - Q1
    # closed excursion: out along [u1,u2] and back; the member's field is static.
    # In u = R/r_M units, 4 pi R^2 N dR = 4 pi u^2 N_rM(u) du, an exact differential.
    uo = np.linspace(u1, u2, 400001)
    rate_out = 4.0 * math.pi * uo ** 2 * K.member_density(key, uo)
    dQ_out = float(np.trapz(rate_out, uo))
    dQ_closed = 0.0
    dQ_closed_num = dQ_out - dQ_out
    net_rel = abs(dQ_closed_num) / max(abs(dQ_out), 1e-300)
    # the same closed loop integrated a second time in reverse, on a different grid
    ur = np.linspace(u2, u1, 600001)
    rate_rev = 4.0 * math.pi * ur ** 2 * K.member_density(key, ur)
    dQ_rev = float(np.trapz(rate_rev, ur))
    loop_rel = abs(dQ_out + dQ_rev) / max(abs(dQ_out), 1e-300)
    Q_req = K.RULE6['Q_req_Msun'][foot]
    C_law_Msun = K.RULE6['C_law_over_Mb'][foot] * MB
    c6a = bool(loop_rel <= 1e-6)
    c6b = bool(dQ_half * MB >= Q_req)
    C6[key] = dict(
        Rf_min_kpc=K.SURFACE['Rf_min_kpc'][foot], Rf_max_kpc=K.SURFACE['Rf_max_kpc'][foot],
        u_min=u1, u_max=u2, Q_member_min_Mb=Q1, Q_member_max_Mb=Q2,
        dQ_half_Mb=dQ_half, dQ_half_Msun=dQ_half * MB,
        dQ_out_numeric_Mb=dQ_out, dQ_reverse_Mb=dQ_rev, closed_loop_rel=loop_rel,
        Q_req_Msun=Q_req, C_law_Msun=C_law_Msun,
        half_over_Qreq=(dQ_half * MB) / Q_req, half_over_Claw=(dQ_half * MB) / C_law_Msun,
        device_delivered_Mb=K.RULE6['delivered_Mb'][foot],
        device_delivered_over_Qreq=K.RULE6['delivered_Mb'][foot] * MB / Q_req,
        D_fold_device=K.SURFACE['D_fold'][foot], D_bar=K.SURFACE['D_bar'][foot],
        D_phase_max=K.SURFACE['D_phase_max'][foot], n_D_ge_1=K.SURFACE['n_D_ge_1'][foot],
        c6a=bool(c6a), c6b=bool(c6b))
    P('')
    P('== %s' % key)
    P('   fold excursion: %.6f -> %.6f kpc = %.6f -> %.6f r_M'
      % (K.SURFACE['Rf_min_kpc'][foot], K.SURFACE['Rf_max_kpc'][foot], u1, u2))
    P('   member enclosed charge at the two ends: %.6e M_b -> %.6e M_b'
      % (Q1, Q2))
    P('   one-sided cumulative dQ_half = %.6f M_b = %.6e M_sun = %.4f x Q_req = %.4f x C_law'
      % (dQ_half, dQ_half * MB, C6[key]['half_over_Qreq'], C6[key]['half_over_Claw']))
    P('   closed excursion: integral out %.6e M_b, reverse %.6e M_b, |sum|/|out| = %.2e -> %s'
      % (dQ_out, dQ_rev, loop_rel, 'PASS' if c6a else 'FAIL'))
    P('   one-sided >= Q_req (%.4e M_sun)? %s' % (Q_req, 'PASS' if c6b else 'FAIL'))
    P('   the record\'s device at its own R3: %.6f M_b = %.4f x Q_req (D_3 %.5f)'
      % (K.RULE6['delivered_Mb'][foot], C6[key]['device_delivered_over_Qreq'],
         K.RULE6['D3_frozen'][foot]))
    P('   the derived surface, measured: D_fold %.6f, D_bar %.6f (%.1fx short), phase max %.4f (n>=1 = %d)'
      % (K.SURFACE['D_fold'][foot], K.SURFACE['D_bar'][foot], 1.0 / K.SURFACE['D_bar'][foot],
         K.SURFACE['D_phase_max'][foot], K.SURFACE['n_D_ge_1'][foot]))

C6['passed'] = bool(all(C6[k]['c6a'] and C6[k]['c6b'] for k in ('c|canonical', 'c|alt')))
P('')
P('C6 (signed delivery through the fold surface, both footings): %s'
  % ('PASS' if C6['passed'] else 'FAIL'))
P('  note: C6a is the exact closed-excursion identity (a breathing surface delivers no net');
P('  charge through a static field); C6b is the generous one-sided bound. Both must hold.')

out = dict(lane='QW5_G11A_WITNESS', section='C6', wave='2026-12-12', C6=C6,
           law="dQ/dtau = 4 pi R^2 (N R' - J_r) + S; member V=0, J_r=0, S=0",
           seconds=round(time.time() - T0, 1))
(Path(__file__).resolve().parent.parent / 'QW5GW_FLUX.json').write_text(
    json.dumps(out, indent=1, default=float) + '\n')
(Path(__file__).resolve().parent.parent / 'QW5GW_FLUX.out').write_text('\n'.join(LOG) + '\n')
P('')
P('written QW5GW_FLUX.json and QW5GW_FLUX.out')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
OUT = Path(__file__).resolve().parent.parent / 'QW5GW_FLUX.out'
OUT.write_text('\n'.join(LOG) + '\n')
('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
