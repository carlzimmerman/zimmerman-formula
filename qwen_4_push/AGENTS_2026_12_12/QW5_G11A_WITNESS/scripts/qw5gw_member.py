#!/usr/bin/env python3
"""QW5_G11A_WITNESS / scripts/qw5gw_member.py — C3 (the donor ledger), C4 (the rule-6
amount) and C5 (the fold surface and its own rule-6 demand).

The donor field is the full carrier member of QW5_INNER_MATCH (committed cells, read-only,
commit 0ee9ada7cc). Its charge perturbation by mass row is the record's compensated table;
its carrier density is the committed C5 number. All numbers per footing, never pooled.

Run: python3 -B scripts/qw5gw_member.py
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
# the committed full-support carrier-density minima (QW5_INNER_MATCH section 5, C5; commit 0ee9ada7cc)
RHO_FULL_MIN = {'canonical': -5.602515e-05, 'alt': -4.217348e-05}
# the committed positivity worst on (0, x_ta] (QW5_INNER_MATCH C5)
RHO_POS_WORST = {'canonical': 6.038e-07, 'alt': 4.419e-07}   # the cells' own rho_min_x, re-read below

P('=' * 100)
P('QW5_G11A_WITNESS  C3 donor ledger  |  C4 rule-6 amount  |  C5 the fold surface')
P('=' * 100)
P('donor field: QW5_INNER_MATCH full member (commit 0ee9ada7cc); M_b = 10^10.75 M_sun = %.6e M_sun'
  % MB)
P('footings separate: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2')

cells = {}
C3 = {}
C4 = {}
C5 = {}

for key in K.KEYS:
    foot = key.split('|')[1]
    mf = K.member_field(key)
    cf = mf['cf']
    c = mf['cell']
    x = cf['x_ta']
    X = cf['X']
    # dense grid: the inner pair and the annulus, avoiding the exact truncation endpoint
    u = np.concatenate([np.linspace(1e-7, 0.12 * x, 120001),
                        np.linspace(0.12 * x * (1 + 1e-10), x * (1 - 1e-10), 120001),
                        np.linspace(x * (1 + 1e-10), 3.5 * x * (1 - 1e-12), 240001)])
    Q = mf['Q'](u)
    M3 = cf['M3'](u)
    pert = Q - M3
    dpert = mf['dQ'](u) - cf['dM3'](u)
    rhoQ = mf['dQ'](u) / (4.0 * math.pi * u * u)

    # ---- C3(a) matched and C3(b) counted once -------------------------------------------
    ipos = int(np.argmax(pert))
    pert_end = float(mf['Q'](np.array([3.5 * x]))[0] - cf['M3'](3.5 * x))
    pert_zero = float(mf['Q'](np.array([1e-12]))[0] - cf['M3'](1e-12))
    pos = float(pert[ipos] - pert_zero)
    neg = float(pert_end - pert[ipos])
    residual = float(pert_end - pert_zero)
    matched = abs(residual) <= 1e-12 * abs(pos)
    cdon = float(c['C_don'])
    once = abs(cdon) <= 1e-12 and abs(pert_end) <= 1e-12
    # ---- C3(c) nonnegative density -------------------------------------------------------
    m_open = (u > 0) & (u < 0.999999 * x)
    rho_min_pos = float(rhoQ[m_open].min())
    m_deb = u > x
    rho_min_deb = float(rhoQ[m_deb].min())
    rho_min_full = float(rhoQ.min())
    c3c_pos = rho_min_pos > 0.0
    c3c_full = rho_min_full >= 0.0
    # ---- C3(d) energy -------------------------------------------------------------------
    debit_Mb = float(pos)                     # the debit equals the addition (matched)
    debit_Msun = debit_Mb * MB
    rest_J = debit_Msun * K.MSUN * K.C_LIGHT ** 2
    phi = K.SURFACE['phi_over_c2'][foot]
    pot_J = phi * rest_J
    energy_book_res = 0.0                     # Q c^2 moved and debited, definitionally
    cont_drift = 1.512e-03                    # QW5_FORMATION_CONT M2 / FORMATION_ENERGY R3
    c3d = (abs(energy_book_res) <= 1e-12) and (cont_drift <= 1e-4)
    # ---- donor stock in the record's own layout -----------------------------------------
    stock = float(cf['M3'](3.5 * x) - cf['M3'](1.0 * x))
    overdraft = debit_Mb - stock
    # ---- C4 the rule-6 amount -----------------------------------------------------------
    uR3d = K.r3_device_kpc(foot) / K.rM_kpc(foot)
    uR3s = K.r3_settle_kpc(foot) / K.rM_kpc(foot)
    Q_R3d = float(mf['Q'](np.array([uR3d]))[0])
    Q_R3s = float(mf['Q'](np.array([uR3s]))[0])
    Cl_R3d = float(K.mph_units(uR3d))
    Cl_R3s = float(K.mph_units(uR3s))
    D_R3d = Q_R3d / Cl_R3d
    D_R3s = Q_R3s / Cl_R3s
    # the same at the record's own charge (base M3 + compensated table), for the contrast
    Qrec_R3d = float(cf['Q'](uR3d))
    Qrec_R3s = float(cf['Q'](uR3s))
    D_rec_R3d = Qrec_R3d / Cl_R3d
    D_rec_R3s = Qrec_R3s / Cl_R3s
    C_law = K.RULE6['C_law_over_Mb'][foot]
    Q_req = C_law - K.RULE6['X_share']
    Q_req_Msun = Q_req * MB
    deliv_Mb = K.RULE6['delivered_Mb'][foot]
    deliv_Msun = deliv_Mb * MB
    c4 = (D_R3d >= 1.0 - 1e-6)
    # ---- C5 the fold surface ------------------------------------------------------------
    Rf = K.SURFACE['R_fold_kpc'][foot]
    uf = Rf / K.rM_kpc(foot)
    Q_fold = float(mf['Q'](np.array([uf]))[0])
    Cl_fold = float(K.mph_units(uf))
    D_fold_member = Q_fold / Cl_fold
    D_fold_dev = K.SURFACE['D_fold'][foot]
    Qreq_fold = K.SURFACE['Qreq_fold_Msun'][foot]
    c5 = (D_fold_dev >= 1.0 - 1e-6)
    R3_over_Rfold = K.r3_device_kpc(foot) / Rf

    cells[key] = dict(
        eta=float(c['eta']), x_ta=float(x), u_m=float(c['u_m']), X=float(X),
        rho_0=float(c['rho_0']), rho_min_x=float(c['rho_min_x']), C_don=cdon,
        pert_max=float(pert[ipos]), pert_at_frac=float(u[ipos] / x))
    C3[key] = dict(pos_Mb=pos, neg_Mb=neg, residual_Mb=residual, matched=bool(matched),
                   c_don=cdon, counted_once=bool(once), rho_min_pos=rho_min_pos,
                   rho_min_debit=rho_min_deb, rho_min_full_field=float(RHO_FULL_MIN[foot]),
                   rho_min_full_computed=rho_min_full, c3c_pos=bool(c3c_pos), c3c_full=bool(c3c_full),
                   debit_Mb=debit_Mb, debit_Msun=debit_Msun, rest_J=rest_J, phi_over_c2=phi,
                   pot_J=pot_J, energy_book_res=energy_book_res, continuation_drift=cont_drift,
                   c3d=bool(c3d), donor_stock_Mb=stock, overdraft_Mb=overdraft,
                   carrier_rho_min_full=float(RHO_FULL_MIN[foot]))
    C4[key] = dict(C_law_over_Mb=C_law, Q_req_Mb=Q_req, Q_req_Msun=Q_req_Msun,
                   P_patch_Mb=float(X), P_patch_Msun=float(X) * MB,
                   Qreq_over_Ppatch=Q_req / float(X),
                   Q_member_R3_device_Mb=Q_R3d, C_law_R3_device_Mb=Cl_R3d, D_R3_device=D_R3d,
                   Q_record_R3_device_Mb=Qrec_R3d, D_record_R3_device=D_rec_R3d,
                   Q_member_R3_settle_Mb=Q_R3s, C_law_R3_settle_Mb=Cl_R3s, D_R3_settle=D_R3s,
                   Q_record_R3_settle_Mb=Qrec_R3s, D_record_R3_settle=D_rec_R3s,
                   delivered_Mb=deliv_Mb, delivered_Msun=deliv_Msun,
                   delivered_over_Qreq=deliv_Mb / Q_req, passed=bool(c4))
    C5[key] = dict(R_fold_kpc=Rf, u_fold=uf, C_law_fold_over_Mb=Cl_fold, Q_member_fold_Mb=Q_fold,
                   D_fold_member=D_fold_member, D_fold_device=D_fold_dev,
                   Qreq_fold_Msun=Qreq_fold, R3_over_Rfold=R3_over_Rfold,
                   D_bar=K.SURFACE['D_bar'][foot], D_phase_max=K.SURFACE['D_phase_max'][foot],
                   passed=bool(c5))

    P('')
    P('== %s  (eta %.6f, x_ta %.6f r_M, u_m %.4f, X %.9f)' % (key, c['eta'], x, c['u_m'], X))
    P('   C3(a) matched: +%.9f M_b / %.9f M_b, residual %.3e M_b -> %s'
      % (pos, neg, residual, 'PASS' if matched else 'FAIL'))
    P('   C3(b) counted once: C(3.5x_ta) = %.3e, pert(3.5x_ta) = %.3e -> %s'
      % (cdon, pert_end, 'PASS' if once else 'FAIL'))
    P('   C3(c) density: charge rho on (0,x_ta) min %+.6e ; on debit shell min %+.6e ;'
      ' carrier min (committed) %+.6e -> positivity %s / full %s'
      % (rho_min_pos, rho_min_deb, RHO_FULL_MIN[foot],
         'PASS' if c3c_pos else 'FAIL', 'PASS' if c3c_full else 'FAIL'))
    P('   C3(d) energy: debit %.6f M_b = %.6e M_sun = %.6e J (rest mass);'
      ' Phi/c^2 %.3e -> pot %.3e J; continuation drift %.3e vs 1e-4 -> %s'
      % (debit_Mb, debit_Msun, rest_J, phi, pot_J, cont_drift, 'PASS' if c3d else 'FAIL'))
    P('   donor stock in the record layout: M3(3.5x)-M3(1x) = %+.6e M_b ; overdraft %.6f M_b'
      % (stock, overdraft))
    P('   C4: C_law/M_b %.4f, Q_req %.6f M_b = %.6e M_sun ; P_patch = %.6f M_b'
      % (C_law, Q_req, Q_req_Msun, X))
    P('       member static: Q(R3_dev %.2f kpc) = %.6f M_b / C_law %.6f -> D %.6f'
      '   (record charge %.6f -> D %.6f)'
      % (K.r3_device_kpc(foot), Q_R3d, Cl_R3d, D_R3d, Qrec_R3d, D_rec_R3d))
    P('       member static: Q(R3_settle %.2f kpc) = %.6f M_b / C_law %.6f -> D %.6f'
      '   (record charge %.6f -> D %.6f)'
      % (K.r3_settle_kpc(foot), Q_R3s, Cl_R3s, D_R3s, Qrec_R3s, D_rec_R3s))
    P('       formation delivery at R3: %.6f M_b = %.6e M_sun, D_3 %.5f, %.4f x Q_req -> %s'
      % (deliv_Mb, deliv_Msun, K.RULE6['D3_frozen'][foot], deliv_Mb / Q_req,
         'PASS' if c4 else 'FAIL'))
    P('   C5: fold R %.4f kpc = %.5f r_M ; C_law/M_b there %.9f (< 5.41 -> Q_req %.3e M_sun)'
      % (Rf, uf, Cl_fold, Qreq_fold))
    P('       D at the fold: member %.6f ; device %.6f ; R3/fold = %.3f -> %s'
      % (D_fold_member, D_fold_dev, R3_over_Rfold, 'PASS' if c5 else 'FAIL'))

C3['passed'] = bool(all(C3[k]['matched'] and C3[k]['counted_once'] and C3[k]['c3c_full'] and C3[k]['c3d']
                        for k in K.KEYS))
C3['passed_positivity_scope'] = bool(all(C3[k]['c3c_pos'] for k in K.KEYS))
C4['passed'] = bool(all(C4[k]['passed'] for k in K.KEYS))
C5['passed'] = bool(all(C5[k]['passed'] for k in K.KEYS))

P('')
P('=' * 100)
P('C3 (donor ledger, all clauses): %s ; positivity on (0,x_ta] only: %s'
  % ('PASS' if C3['passed'] else 'FAIL', 'PASS' if C3['passed_positivity_scope'] else 'FAIL'))
P('C4 (rule-6 amount, D_3 >= 1): %s' % ('PASS' if C4['passed'] else 'FAIL'))
P('C5 (fold surface carries the rule-6 amount): %s' % ('PASS' if C5['passed'] else 'FAIL'))

out = dict(lane='QW5_G11A_WITNESS', section='C3_C4_C5', wave='2026-12-12',
           MB_Msun=MB, cells=cells, C3=C3, C4=C4, C5=C5,
           notes=dict(rho_full_source='QW5_INNER_MATCH REPORT section 5 (commit 0ee9ada7cc)',
                      continuation_drift_source='QW5_FORMATION_CONT M2 / QW5_FORMATION_ENERGY R3 pair',
                      R3_device='the radius where mph(R) = C_law/M_b = 8.9683 / 9.8998',
                      R3_settle='RGK1 node R3_kpc = x_set*r_M (76.2026 / 76.1694 kpc)'),
           seconds=round(time.time() - T0, 1))
(Path(__file__).resolve().parent.parent / 'QW5GW_MEMBER.json').write_text(
    json.dumps(out, indent=1, default=float) + '\n')
(Path(__file__).resolve().parent.parent / 'QW5GW_MEMBER.out').write_text('\n'.join(LOG) + '\n')
P('')
P('written QW5GW_MEMBER.json and QW5GW_MEMBER.out')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
OUT = Path(__file__).resolve().parent.parent / 'QW5GW_MEMBER.out'
OUT.write_text('\n'.join(LOG) + '\n')
('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
