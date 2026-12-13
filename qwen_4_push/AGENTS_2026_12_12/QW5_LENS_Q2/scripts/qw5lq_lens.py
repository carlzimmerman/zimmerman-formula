#!/usr/bin/env python3
"""QW5_LENS_Q2 · the F2K34 q2 = -0.02 member at the frozen lensing estimator: DeltaSigma, kappa, f_DM,
the SLACS and X-COP comparisons, the lift against the q2 = 0 member, and the q2 = -0.05 sensitivity row.

Estimator and data readers: QW5_MEMBER_VS_LENS (commit 19349cbf6b), imported read-only.  Member:
QW5_Q2NEG's F2K34 witness (commit 2b36579c6f), re-constructed by its committed read-only construction.
No fitted parameter.  Footings separate everywhere; never pooled.

Writes QW5LQ_LENS.out and QW5LQ_lens.json.

Run: python3 -B scripts/qw5lq_lens.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import resource
import runpy
import sys
import time
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(HERE))
import qw5lq_common as L  # noqa: E402

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


# ------------------------------------------------------------------ header
P('=' * 118)
P('QW5_LENS_Q2  the F2K34 q2 = -0.02 member at the frozen SLACS / X-COP lensing estimator')
P('=' * 118)
P('member: QW5_Q2NEG F2K34 witness (result 2b36579c6f, criteria 80f3c76946): quintic B-spline carrier')
P('        on [0, 0.20 x_ta], target q2 = -2.000e-02 (Q_u(0+) = -4.000e-02), joined to the record annulus;')
P('        six cells (c/m/p x canonical/alt) at log10 M_b = 10.75, z = 0.3, mu = 198/Mpc (MKV1).')
P('estimator: QW5_MEMBER_VS_LENS (criteria 19349cbf6b), imported read-only: the SAME projection, ESD and')
P('        same-Lambda subtraction the q2 = 0 member was taken to (control B checks the reproduction).')
P('geometry: z_l = %.2f  z_s = %.2f  D_eff = %.6f Gpc  L = chi(z_s) = %.6f Gpc'
  % (L.GEOM['zl'], L.GEOM['zs'], L.DEFF / L.GPC, L.LPATH / L.GPC))
P('constants: G = %.4e  c = %.0f  MSUN = %.4e  KPC = %.4e  MPC = %.4e'
  % (L.G_SI, L.C_LIGHT, L.MSUN, L.KPC, L.MPC))
P('footings separate, never pooled: canonical a0 = %.4e  alt a0 = %.4e m/s^2' % (L.A0['canonical'], L.A0['alt']))
P('lensing mass T = 1 + Q, NEVER 1 + C (the carrier-for-charge twin, T4). The baryon is a point M_b.')
P('frozen data: SLACS f_DM,obs = 60.5%% Chabrier (16-84 50.0-67.0) / 31.0%% Salpeter (10.0-41.0);')
P('             X-COP R = 1.6448 canonical / 1.5153 alt.  Classification rules are the frozen ones.')
P('')

# ------------------------------------------------------------------ A0 reconstruction
P('-' * 118)
P('A0  F2K34 reconstruction control (thresholds 1e-9 abs/rel, 1e-12 rel on the C anchors; booleans equal)')
P('    the member re-constructed by the committed read-only QW5_Q2NEG construction vs its stored witness table')
CELLS = {}
a0_ok = True
A0 = {}
for key in L.KEYS:
    v, f = key.split('|')
    cell, basis, mem = L.make_member(v, f, -0.02)
    prof = L.profile_of(cell, mem)
    b = L.Q2.battery(cell, mem)
    st = L.WIT[key]
    rows = [
        ('q2_fit', abs(b['q2_fit'] - st['q2_fit']), 1e-9, 'abs'),
        ('q3_fit', abs(b['q3_fit'] / st['q3_fit'] - 1.0), 1e-9, 'rel'),
        ('Q_u1', abs(b['Q_u1'] / st['Q_u1'] - 1.0), 1e-9, 'rel'),
        ('Q_um', abs(b['Q_um'] / st['Q_um'] - 1.0), 1e-9, 'rel'),
        ('rho0', abs(b['rho0'] / st['rho0'] - 1.0), 1e-9, 'rel'),
        ('c3', abs(b['c3'] / st['c3'] - 1.0), 1e-9, 'rel'),
        ('energy', abs(b['energy'] / st['energy'] - 1.0), 1e-9, 'rel'),
        ('C_08', abs(b['C_08'] / st['C_08'] - 1.0), 1e-12, 'rel'),
        ('C_x', abs(b['C_x'] / st['C_x'] - 1.0), 1e-12, 'rel'),
        ('ratio', abs(b['ratio'] / st['ratio'] - 1.0), 1e-12, 'rel'),
    ]
    bools = {z: bool(b[z]) == bool(st[z]) for z in ('Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')}
    ok = all(r[1] <= r[2] for r in rows) and all(bools.values()) and bool(b['Z2'] and b['Z3'] and b['Z8'] and b['Z7'])
    a0_ok &= ok
    # derivative diagnostic: analytic Qu vs a central difference of Q on the inner piece
    uu = np.array([0.1, 0.5, 0.9]) * cell.um
    h = 1e-4 * cell.um
    qp = mem.derive(uu + h)['Q']
    qm = mem.derive(uu - h)['Q']
    qd = (qp - qm) / (2 * h)
    drel = float(np.max(np.abs(L.qu_spline(mem, uu) / qd - 1.0)))
    P('    %-12s q2fit %+.12e  q3 %.9f  Q_u1 %.9f  Q_um %.9f  rho0 %.6e  c3 %.9f  E %.6f'
      % (key, b['q2_fit'], b['q3_fit'], b['Q_u1'], b['Q_um'], b['rho0'], b['c3'], b['energy']))
    P('                 C_08 %.9f  C_x %.9f  ratio %.9f  Z2/Z3/Z4/Z5/Z6/Z8/Z7 %s  dQu_analytic %.1e -> %s'
      % (b['C_08'], b['C_x'], b['ratio'], ''.join('1' if bools[z] else '0' for z in ('Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')),
         drel, 'PASS' if ok else 'FAIL'))
    A0[key] = dict(rows={r[0]: dict(value=r[1], threshold=r[2], kind=r[3]) for r in rows},
                   bools=bools, dQu_analytic=drel, pass_=bool(ok),
                   stored=dict(q2_fit=st['q2_fit'], q3_fit=st['q3_fit'], Q_u1=st['Q_u1'], Q_um=st['Q_um'],
                               rho0=st['rho0'], c3=st['c3'], energy=st['energy'], C_08=st['C_08'],
                               C_x=st['C_x'], ratio=st['ratio']))
    CELLS[key] = dict(cell=cell, mem=mem, prof=prof, battery=b,
                      base=L.profile_stored(v, f))
P('    A0 %s' % ('PASS 6/6' if a0_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ A1 charge identity and hole
P('-' * 118)
P('A1  charge identity and hole (thresholds: 1e-9 at the shell edges + u_m, 1e-12 at u1/u_m; q2 < 0)')
a1_ok = True
A1 = {}
for key in L.KEYS:
    c = CELLS[key]
    prof, cell = c['prof'], c['cell']
    rows, worst = [], 0.0
    for e in list(L.SHELL_EDGES) + [L.UM_FRAC]:
        u = float(e) * cell.x
        qm = float(prof['Q'](np.array([u]))[0])
        qr = float(prof['Q_rec'](np.array([u]))[0])
        worst = max(worst, abs(qm - qr))
        rows.append(dict(edge=float(e), u=u, Q_member=qm, Q_rec=qr, diff=qm - qr))
    u1, um = cell.u1, cell.um
    dq1 = abs(float(prof['Q'](np.array([u1]))[0]) / float(prof['Q_rec'](np.array([u1]))[0]) - 1.0)
    dqm = abs(float(prof['Q'](np.array([um]))[0]) / float(prof['Q_rec'](np.array([um]))[0]) - 1.0)
    b = c['battery']
    neg = b['u_z'] > 0.0 and b['Qmin'] < 0.0
    ub = np.linspace(u1, um, 2001)
    band = float(np.max(np.abs(prof['Q'](ub) / prof['Q_rec'](ub) - 1.0)))
    ok = bool(worst <= 1e-9 and dq1 <= 1e-12 and dqm <= 1e-12 and b['q2_fit'] < 0.0 and neg
              and abs(b['q2_fit'] + 0.02) <= 1e-9)
    a1_ok &= ok
    P('    %-12s worst |Q_m - Q_rec| = %.2e (1e-9)  dQ(u1) = %.2e  dQ(u_m) = %.2e (1e-12)  q2_fit = %+.6e  '
      'u_z = %.4f  Qmin = %+.4e  band dev %.4f -> %s'
      % (key, worst, dq1, dqm, b['q2_fit'], b['u_z'], b['Qmin'], band, 'PASS' if ok else 'FAIL'))
    A1[key] = dict(rows=rows, worst=worst, dQ_u1=dq1, dQ_um=dqm, q2_fit=b['q2_fit'], u_z=b['u_z'],
                   Qmin=b['Qmin'], band_dev=band, band_dev_at_frac=None, pass_=bool(ok))
P('    A1 %s ; the [0.12, 0.20] x_ta band deviation is printed as the measured exception (D2)' % ('PASS 6/6' if a1_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ A2 Lambda background
P('-' * 118)
P('A2  same-Lambda background (thresholds 1e-9 rel on kappa_bg, 1e-9 on the -6 route ratio, 1e-12 uniform ESD)')
A2 = {}
a2_ok = True
R_E_ESD = np.linspace(0.0, 3.0e5, 6001)
for f in L.FOOTINGS:
    kb = L.K.kappa_bg(L.A0[f])
    rel = abs(kb / L.FROZEN_KBG[f] - 1.0)
    kbm = L.K.kappa_bg_mass(L.A0[f])
    r6 = kbm / kb
    rhoL = L.K.rho_Lambda(L.A0[f])
    col = rhoL * L.LPATH
    # a uniform column: Sigma_bar(<R) - Sigma = 0 identically; measured through the same quadrature.
    # The trapezoid rule is exact for the linear integrand R'*Sigma on [0,R], so the cumulative from R=0
    # returns Sigma to roundoff at every R (an earlier run integrated over the whole array instead of
    # cumulatively and printed a spurious 9.0e16 - DEPARTURES D1).
    y = R_E_ESD * col
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(R_E_ESD))])
    sb = np.where(R_E_ESD > 0.0, 2.0 * cum / np.maximum(R_E_ESD ** 2, 1e-300), col)
    ds_uniform = float(np.max(np.abs(sb - col) / col))
    ok = bool(rel <= 1e-9 and abs(r6 + 6.0) <= 1e-9 * 6.0 and ds_uniform <= 1e-12)
    a2_ok &= ok
    P('    %-10s kappa_bg = %+.12e (frozen %+.12e, rel %.1e)  kappa_bg,mass = %+.12e  mass/pot %.9f  '
      'uniform column %.7f kg/m^2  max|DS_uniform|/Sigma %.1e -> %s'
      % (f, kb, L.FROZEN_KBG[f], rel, kbm, r6, col, ds_uniform, 'PASS' if ok else 'FAIL'))
    A2[f] = dict(kappa_bg=kb, kappa_bg_frozen=L.FROZEN_KBG[f], rel=rel, kappa_bg_mass=kbm,
                 ratio_mass_to_potential=r6, rho_Lambda=rhoL, column_kg_m2=col,
                 ds_uniform_rel=ds_uniform, pass_=bool(ok))
P('')

# ------------------------------------------------------------------ A3 projection control
P('-' * 118)
P('A3  projection control against the record SRH1R implementation (threshold 1e-9 relative)')
SRH = runpy.run_path(str(L.REPO / 'closure_2026_11_10' / 'SRH1R_blind_lensing_regrade' / 'srh1r_model.py'))
A3 = {}
a3_ok = True
R_A3 = np.array([30.0, 100.0, 300.0])
for f in L.FOOTINGS:
    X = float(L.K.node('c', f)[0]['X'])
    rM = L.K.r_M(1e11, f)
    prof = L.K.law_profile(f)
    L1 = SRH['layout'](1e11, 0.3, f, ('one1', X))
    srh = np.asarray(SRH['dsig_exact'](L1, R_A3, n=512), float)
    mine = np.array([L.obs(prof, Rk * L.KPC / rM, 1e11, rM, L.A0[f])['DS_Msun_kpc2'] for Rk in R_A3])
    rel = mine / srh - 1.0
    ok = bool(np.max(np.abs(rel)) <= 1e-9)
    a3_ok &= ok
    P('    %-10s SRH1R DeltaSigma at 30/100/300 kpc: %.6e %.6e %.6e ; lane: %.6e %.6e %.6e ; rel %.2e %.2e %.2e -> %s'
      % (f, srh[0], srh[1], srh[2], mine[0], mine[1], mine[2], rel[0], rel[1], rel[2], 'PASS' if ok else 'FAIL'))
    A3[f] = dict(R_kpc=R_A3.tolist(), srh_DeltaSigma=srh.tolist(), lane=mine.tolist(), rel=rel.tolist(), pass_=bool(ok))
P('    A3 %s' % ('PASS 2/2' if a3_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ A4 data read
P('-' * 118)
P('A4  data read (control): committed Auger+2009 SLACS table, frozen sha256, 70 lenses, frozen medians')
S, sha = L.K.slacs_lenses()
ok_sha = (sha == L.K.SLACS_SHA)
RE = np.array([d['RE'] for d in S])
off = np.array([math.log10(L.K.slacs_sigma_crit(d) * math.pi * (d['RE'] * L.KPC) ** 2 / L.MSUN) - d['lME'] for d in S])
ok_geo = bool(abs(np.median(off)) <= 0.01 and off.std() <= 0.01)
Fc = np.array([d['Fc'] for d in S], float)
Fs = np.array([d['Fs'] for d in S], float)
fobs_c = float(np.median(1.0 - Fc))
fobs_s = float(np.median(1.0 - Fs))
ok_obs = bool(abs(fobs_c - L.FOBS['Chabrier']) <= 1e-3 and abs(fobs_s - L.FOBS['Salpeter']) <= 1e-3)
a4_ok = bool(ok_sha and len(S) == 70 and ok_geo and ok_obs)
P('    sha256 %s ; N = %d ; M_E geometry median %+.4f dex scatter %.4f dex ; f_obs median Chabrier %.4f Salpeter %.4f -> %s'
  % ('MATCHES' if ok_sha else 'DIFFERS', len(S), np.median(off), off.std(), fobs_c, fobs_s, 'PASS' if a4_ok else 'FAIL'))
A4 = dict(sha256=sha, sha_ok=bool(ok_sha), N=len(S), f_obs_Chabrier=fobs_c, f_obs_Salpeter=fobs_s,
          ME_median_dex=float(np.median(off)), ME_scatter_dex=float(off.std()), pass_=bool(a4_ok))
P('')

# ------------------------------------------------------------------ B baseline reproduction
P('-' * 118)
P('B   baseline reproduction: the frozen q2 = 0 member, SAME estimator, vs QW5_MEMBER_VS_LENS stored values')
P('    (threshold 1e-6 absolute on f_DM(<R_E); 1e-3 on the X-COP median R_member)')
B = {}
b_ok = True
for f in L.FOOTINGS:
    base = L.profile_stored('c', f)
    for imf in L.IMFS:
        r = L.slacs_f(base, f, imf, S)
        ref = L.MVL_SLACS[f'{f}|{imf}']['member']
        d = abs(r['median'] - ref)
        ok = d <= 1e-6
        b_ok &= ok
        P('    %-10s %-9s baseline f_DM(<R_E) = %.9f vs stored %.9f  |diff| = %.1e -> %s'
          % (f, imf, r['median'], ref, d, 'PASS' if ok else 'FAIL'))
        B[f'{f}|{imf}'] = dict(median=r['median'], stored=ref, diff=d, pass_=bool(ok))
    xb = L.xcop_block(base, f)
    ref = L.MVL_XCOP[f]['median_R_member']
    d = abs(xb['median_R_member'] - ref)
    ok = d <= 1e-3
    b_ok &= ok
    P('    %-10s X-COP baseline median R_member = %.6f vs stored %.6f  |diff| = %.1e -> %s'
      % (f, xb['median_R_member'], ref, d, 'PASS' if ok else 'FAIL'))
    B[f'XCOP|{f}'] = dict(median=xb['median_R_member'], stored=ref, diff=d, pass_=bool(ok))
P('    B %s' % ('PASS 6/6' if b_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ P1 SLACS
P('-' * 118)
P('P1  SLACS f_DM(<R_E): F2K34 q2 = -0.02 per cell and per IMF, against the frozen data')
P('    rule: MATCH iff |f - f_obs| <= 0.05 ; GAP iff > 0.05 and f >= f_obs/10 ; FAIL iff f < f_obs/10')
P('    %-12s %-9s %-11s %-16s %-11s %-11s %-11s %-9s %-8s %-8s'
  % ('cell', 'IMF', 'f_member', '16-84', 'f_zero', 'record', 'SLX1', 'data', 'gap', 'word'))
P1 = {}
RECORD = {}
for f in L.FOOTINGS:
    law = L.K.law_profile(f)
    for imf in L.IMFS:
        RECORD[f'{f}|{imf}'] = L.slacs_f(law, f, imf, S)
for key in L.KEYS:
    v, f = key.split('|')
    prof = CELLS[key]['prof']
    base = CELLS[key]['base']
    for imf in L.IMFS:
        r = L.slacs_f(prof, f, imf, S)
        rb = L.slacs_f(base, f, imf, S)
        obs = L.FOBS[imf]
        word = L.classify_slacs(r['median'], obs)
        gap = r['median'] - obs
        lift = r['median'] - rb['median']
        ratio = r['median'] / rb['median'] if rb['median'] else float('nan')
        gapfrac = lift / (obs - rb['median']) if obs != rb['median'] else float('nan')
        rr = RECORD[f'{f}|{imf}']
        P('    %-12s %-9s %.6f  %.6f-%.6f  %.6f  %.6f  %.6f  %.3f  %+.4f  %s'
          % (key, imf, r['median'], r['p16'], r['p84'], rb['median'], rr['median'],
             L.SLX1_FPRED[f'{f}|{imf}'], obs, gap, word))
        P1[f'{key}|{imf}'] = dict(median=r['median'], p16=r['p16'], p84=r['p84'],
                                  uE_median=r['uE_median'], uE_min=r['uE_min'], uE_max=r['uE_max'],
                                  baseline=rb['median'], baseline_16=rb['p16'], baseline_84=rb['p84'],
                                  record_same_estimator=rr['median'], slx1=L.SLX1_FPRED[f'{f}|{imf}'],
                                  obs=obs, gap=gap, f_over_obs=r['median'] / obs, word=word,
                                  lift=lift, ratio_to_baseline=ratio, gap_fraction=gapfrac,
                                  f_over_baseline_record=r['median'] / rr['median'],
                                  f_over_slx1=r['median'] / L.SLX1_FPRED[f'{f}|{imf}'])
P('')

# ------------------------------------------------------------------ P2 lensing table
P('-' * 118)
P('P2  the member lensing table (no gate; the prediction): per cell and footing')
P('    Sigma in Msun/kpc^2, 4G DeltaSigma in m/s^2, rho_dim = Q_u/(4 pi u^2), u = R/r_M')
P2 = {}
UGRID = [1e-3, 0.02, 0.05, 0.08, 0.10, 0.12, 0.16, 0.20, 0.42, 0.80, 1.00, 1.70, 3.50]
for key in L.KEYS:
    v, f = key.split('|')
    c = CELLS[key]
    prof, cell, mem = c['prof'], c['cell'], c['mem']
    rM, a0, Mb = prof['rM'], prof['a0'], prof['Mb']
    P('    ' + '-' * 110)
    P('    %s  x_ta = %.4f (%.4f Mpc)  r_M = %.4f kpc  eta = %.9f  q2 = -0.02'
      % (key, cell.x, cell.x * rM / L.MPC, rM / L.KPC, cell.eta))
    P('      kappa_bg = %+.9e (the Lambda-only offset, subtracted; not a lens); kappa_exc = kappa_member' % L.K.kappa_bg(a0))
    P('    %-11s %-12s %-11s %-11s %-11s %-11s %-11s %-11s %-10s %-9s'
      % ('u', 'R [kpc]', 'rho_dim', 'Sigma', 'Sigma_bar', 'DeltaSigma', '4GDS[m/s2]', 'kappa_m', 'f_DM', 'C/Q'))
    rows = []
    uR_list = [x * cell.x for x in UGRID] + [Rk * L.KPC / rM for Rk in (1.0, 3.0, 5.0, 10.0, 30.0, 100.0, 300.0)]
    for uR in uR_list:
        o = L.obs(prof, uR, Mb, rM, a0)
        rho_dim = float(prof['Qu'](np.array([uR]))[0] / (4 * math.pi * uR ** 2))
        if uR < cell.um:
            Cq = float(mem.C_at(uR) / float(prof['Q'](np.array([uR]))[0]))
        else:
            Cq = float(cell.sol.sol(uR)[0] / float(prof['Q'](np.array([uR]))[0]))
        o.update(rho_dim=rho_dim, C_over_Q=Cq, u_over_xta=uR / cell.x)
        rows.append(o)
        P('    %-11.5f %-12.4f %-11.4e %-11.4e %-11.4e %-11.4e %-11.4e %-11.4e %-10.5f %-9.4f'
          % (o['uR'], o['R_kpc'], rho_dim, o['Sigma_Msun_kpc2'], o['Sigma_bar_Msun_kpc2'],
             o['DS_Msun_kpc2'], o['DS_accel'], o['kappa_member'], o['f_DM'], Cq))
    P2[key] = dict(rows=rows, x_ta=cell.x, rM_m=rM, eta=cell.eta, kappa_bg=L.K.kappa_bg(a0))
    # Einstein-radius block
    for imf in L.IMFS:
        e = L.slacs_einstein_block(prof, f, imf, S)
        P('      R_E block %-9s: median R_E %.4f kpc  u_E %.4f  Sigma_dark %.4e  Sigma_bar %.4e  DeltaSigma %.4e'
          '  kappa_m %.4e  4GDS %.4e  f_DM %.6f'
          % (imf, e['R_E'], e['u_E_median'], e['Sigma_dark'], e['Sigma_bar'], e['DeltaSigma'],
             e['kappa_member'], e['DS_accel'], e['f_DM']))
        P2[key][f'einstein|{imf}'] = e
P('')

# ------------------------------------------------------------------ P3 the lift
P('-' * 118)
P('P3  the lift against the q2 = 0 member (positive = toward the data): Delta f = f_q2neg - f_q2zero at R_E')
P('    gap fraction = (med_neg - med_zero)/(f_obs - med_zero), using medians')
P3 = {}
for key in L.KEYS:
    v, f = key.split('|')
    prof = CELLS[key]['prof']
    base = CELLS[key]['base']
    for imf in L.IMFS:
        r = L.slacs_f(prof, f, imf, S)
        rb = L.slacs_f(base, f, imf, S)
        obs = L.FOBS[imf]
        lift = r['median'] - rb['median']
        paired = float(np.median(r['f'] - rb['f']))
        gapfrac = lift / (obs - rb['median'])
        P('    %-12s %-9s f_neg %.6f  f_zero %.6f  Delta %+.6f  ratio %.4f  paired %.6f  gap closed %.4f%%'
          % (key, imf, r['median'], rb['median'], lift, r['median'] / rb['median'], paired, 100.0 * gapfrac))
        P3[f'{key}|{imf}'] = dict(f_neg=r['median'], f_zero=rb['median'], delta=lift,
                                  ratio=r['median'] / rb['median'], paired_median=paired,
                                  gap_fraction=gapfrac, obs=obs)
P('    profile shape: f_neg / f_zero at u/x_ta =')
for key in L.KEYS:
    v, f = key.split('|')
    prof = CELLS[key]['prof']
    base = CELLS[key]['base']
    vals = []
    for frac in (1e-3, 0.02, 0.05, 0.08, 0.10, 0.12, 0.16, 0.20, 0.42, 0.80, 1.00):
        u = frac * CELLS[key]['cell'].x
        a = L.f_dm(prof, u)
        b = L.f_dm(base, u)
        vals.append(dict(frac=frac, u=u, f_neg=a, f_zero=b, delta=a - b, ratio=a / b if b else None))
    P('    %-12s %s' % (key, ' '.join('%.3f' % (v['ratio'] if v['ratio'] is not None else float('nan')) for v in vals)))
    P3[f'{key}|shape'] = dict(rows=vals)
P('')

# ------------------------------------------------------------------ P4 negligible?
P('-' * 118)
P('P4  is the central mass still negligible? frozen rule: negligible iff f_pred < f_obs/10 in every cell')
P4 = {}
for key in L.KEYS:
    for imf in L.IMFS:
        p1 = P1[f'{key}|{imf}']
        thr = p1['obs'] / 10.0
        P4[f'{key}|{imf}'] = dict(f_pred=p1['median'], threshold_fail=thr, margin=p1['median'] / thr,
                                  data_over_member=p1['obs'] / p1['median'],
                                  negligible=bool(p1['median'] < thr))
        P('    %-12s %-9s f_pred %.6f  f_obs/10 %.6f  f/(f_obs/10) %.4f  f_obs/f %.2f  negligible %s'
          % (key, imf, p1['median'], thr, p1['median'] / thr, p1['obs'] / p1['median'],
             'YES' if p1['median'] < thr else 'NO'))
P('')

# ------------------------------------------------------------------ P5 X-COP
P('-' * 118)
P('P5  X-COP R500 (PORT: the member is solved at 10.75; the record has no cluster cell)')
P('    rule: MATCH iff |R_member - R_frozen|/R_frozen <= 0.10 ; GAP otherwise.  R_member/R_data = shortfall.')
P5 = {}
for key in L.KEYS:
    v, f = key.split('|')
    prof = CELLS[key]['prof']
    base = CELLS[key]['base']
    xb = L.xcop_block(prof, f)
    xz = L.xcop_block(base, f)
    med = xb['median_R_member']
    Rf = L.FROZEN_XCOP_R[f]
    word = L.classify_xcop(med, Rf)
    dR = xz['median_R_member'] - med           # positive = the member mass rose, R fell toward the data
    P('    %-12s median R_member %.4f  vs frozen %.4f (rel %.4f)  R/R_data %.4f  baseline %.4f  lift %.4f  %s'
      % (key, med, Rf, abs(med - Rf) / Rf, med / Rf, xz['median_R_member'], dR, word))
    P5[key] = dict(median_R_member=med, frozen_R=Rf, rel=abs(med - Rf) / Rf, word=word,
                   R_over_data=med / Rf, baseline_median=xz['median_R_member'], lift=dR,
                   per_cluster=xb['rows'])
P('    per-cluster rows (representative cells):')
for key in ('c|canonical', 'c|alt'):
    P('    %-12s %-9s %-8s %-8s %-10s %-9s %-9s %-8s %-8s'
      % (key, 'cluster', 'R500', 'u_500', 'Q_member', 'Mph', 'M_mem/Mb', 'R_member', 'R_data'))
    for r in P5[key]['per_cluster']:
        P('                 %-9s %-8.2f %-8.4f %-10.4f %-9.4f %-9.4f %-8.4f %-8.4f'
          % (r['name'], r['R500_kpc'] / 1e3, r['u_500'], r['Q_member'], r['Mph'], r['M_member_over_Mb'],
             r['R_member'], r['R_data']))
# port-independent bound: Q_member <= qmax * Mph on (0, 0.12 x_ta]
qmax = 0.0
for key in L.KEYS:
    cell = CELLS[key]['cell']
    prof = CELLS[key]['prof']
    uu = np.geomspace(1e-6, cell.u1, 3000)
    qmax = max(qmax, float(np.max(prof['Q'](uu) / L.K.Mph(uu))))
qmax = max(1.0, qmax)
PORTP = {}
for f in L.FOOTINGS:
    rows = L.K.xcop_rows(f)
    u500 = np.array([float(p['r_kpc']) / (L.K.r_M(float(p['Mb_tot']), f) / L.KPC) for p in rows])
    mphm = float(np.median([float(L.K.Mph(u)) for u in u500]))
    rbest = float(np.median([p['R'] for p in rows])) * (1.0 + mphm) / (1.0 + qmax * mphm)
    PORTP[f] = dict(qmax=qmax, mph_median=mphm, R_best=rbest)
    P('    %-10s port bound: max Q_member/Mph on (0,0.12 x_ta] = %.4f ; Mph median at R500 = %.4f ;'
      ' best-case R_member >= %.4f (the data need R = 1)' % (f, qmax, mphm, rbest))
P('')

# ------------------------------------------------------------------ P6 dilemma verdict
P('-' * 118)
P('P6  the dilemma reading (frozen arithmetic; a finding, not a new gate word)')
words = [P1[k]['word'] for k in P1]
lifts = [P1[k]['lift'] for k in P1]
if any(w == 'MATCH' for w in words):
    verdict = 'DISSOLVED'
elif all(abs(x) <= 1e-6 for x in lifts):
    verdict = 'NOT DISSOLVED - UNMOVED'
elif all(x >= 0.0 for x in lifts):
    verdict = 'NOT DISSOLVED - LIFTED'
else:
    verdict = 'NOT DISSOLVED - WORSE'
P('    P1 words: %s' % ' '.join('%s=%s' % (k, P1[k]['word']) for k in P1))
P('    P1 lifts: %s' % ' '.join('%+.6f' % x for x in lifts))
P('    verdict: %s' % verdict)
P6 = dict(verdict=verdict, n_match=int(sum(w == 'MATCH' for w in words)),
          n_fail=int(sum(w == 'FAIL' for w in words)), n_gap=int(sum(w == 'GAP' for w in words)),
          lift_min=float(min(lifts)), lift_max=float(max(lifts)))
P('')

# ------------------------------------------------------------------ S1 deep sensitivity
P('-' * 118)
P('S1  sensitivity row: the same F2K34 family at q2 = -5.000e-02 (FAILS the frozen Z1a fit clause by the')
P('    documented estimator bias 1.26e-9 .. 1.68e-9 against 1e-9; NOT a witness)')
S1 = {}
s1_ok = True
for key in L.KEYS:
    v, f = key.split('|')
    cell, basis, mem = L.make_member(v, f, -0.05)
    prof = L.profile_of(cell, mem)
    b = L.Q2.battery(cell, mem)
    st = L.DEEP[key]
    ok = bool(mem.res <= 1e-12 and b['Z2'] and b['Z3'] and b['Z4'] and b['Z5'] and b['Z6'] and b['Z8'] and b['Z7']
              and 1.26e-9 <= b['fit_dev'] <= 1.68e-9 and not b['Z1a'] and not b['Z1a_fit'])
    s1_ok &= ok
    P('    %-12s q2_fit %.15f  fit_dev %.6e (stored %.6e)  Z2..Z8 %s  Z1a %s  rho0 %.4e  Q_u1 %.6f  Q_um %.6f -> %s'
      % (key, b['q2_fit'], b['fit_dev'], st['fit_dev'],
         ''.join('1' if b[z] else '0' for z in ('Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7')),
         'FAIL' if not b['Z1a'] else 'PASS', b['rho0'], b['Q_u1'], b['Q_um'], 'documented' if ok else 'CHECK'))
    S1[key] = dict(q2_fit=b['q2_fit'], fit_dev=b['fit_dev'], fit_dev_stored=st['fit_dev'],
                   Z2=b['Z2'], Z3=b['Z3'], Z4=b['Z4'], Z5=b['Z5'], Z6=b['Z6'], Z8=b['Z8'], Z7=b['Z7'],
                   Z1a=b['Z1a'], Z1a_fit=b['Z1a_fit'], rho0=b['rho0'], Q_u1=b['Q_u1'], Q_um=b['Q_um'],
                   documented=bool(ok))
    for imf in L.IMFS:
        r = L.slacs_f(prof, f, imf, S)
        rw = L.slacs_f(CELLS[key]['prof'], f, imf, S)
        word = L.classify_slacs(r['median'], L.FOBS[imf])
        P('                 %-9s f_DM(<R_E) %.6f (16-84 %.6f-%.6f)  witness %.6f  Delta %+.6f  data %.3f  %s'
          % (imf, r['median'], r['p16'], r['p84'], rw['median'], r['median'] - rw['median'], L.FOBS[imf], word))
        S1[key][f'P1|{imf}'] = dict(median=r['median'], p16=r['p16'], p84=r['p84'],
                                    witness=rw['median'], delta=r['median'] - rw['median'],
                                    obs=L.FOBS[imf], word=word)
    xb = L.xcop_block(prof, f)
    S1[key]['XCOP'] = dict(median_R_member=xb['median_R_member'],
                           word=L.classify_xcop(xb['median_R_member'], L.FROZEN_XCOP_R[f]))
P('    S1 documented range reproduced: %s' % ('YES 6/6' if s1_ok else 'NO - see DEPARTURES'))
P('')

# ------------------------------------------------------------------ summary
a2_full = a2_ok
maxds = max(abs(row['DS_Msun_kpc2']) for c in P2.values() for row in c['rows'])
maxds_SI = maxds * L.MSUN / L.KPC ** 2          # kg/m^2, the same units as the uniform column
for f in L.FOOTINGS:
    col = A2[f]['column_kg_m2']
    A2[f]['uniform_over_max_member_DS'] = A2[f]['ds_uniform_rel'] * col / maxds_SI
    a2_full &= bool(A2[f]['ds_uniform_rel'] * col <= 1e-12 * maxds_SI)
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
all_checks = dict(A0=bool(a0_ok), A1=bool(a1_ok), A2=bool(a2_full), A3=bool(a3_ok), A4=bool(a4_ok), B=bool(b_ok))
P('=' * 118)
P('SUMMARY  checks: %s ; P1 FAIL/ MATCH/GAP counts %d/%d/%d ; P6 %s'
  % (' '.join('%s=%s' % (k, 'PASS' if v else 'FAIL') for k, v in all_checks.items()),
     P6['n_fail'], P6['n_match'], P6['n_gap'], P6['verdict']))
P('    the one-line numbers (canonical c / alt c, Chabrier): f_DM(<R_E) = %.6f / %.6f against 0.605 ;'
  ' q2 = 0 baseline %.6f / %.6f'
  % (P1['c|canonical|Chabrier']['median'], P1['c|alt|Chabrier']['median'],
     P1['c|canonical|Chabrier']['baseline'], P1['c|alt|Chabrier']['baseline']))
P('    Salpeter: %.6f / %.6f against 0.310 ; baseline %.6f / %.6f'
  % (P1['c|canonical|Salpeter']['median'], P1['c|alt|Salpeter']['median'],
     P1['c|canonical|Salpeter']['baseline'], P1['c|alt|Salpeter']['baseline']))
P('    X-COP R_member: %.4f / %.4f against 1.6448 / 1.5153 ; baseline %.4f / %.4f ; S1 deep %.6f / %.6f Chabrier'
  % (P5['c|canonical']['median_R_member'], P5['c|alt']['median_R_member'],
     P5['c|canonical']['baseline_median'], P5['c|alt']['baseline_median'],
     S1['c|canonical']['P1|Chabrier']['median'], S1['c|alt']['P1|Chabrier']['median']))
P('run %.1f s ; peak RSS %.1f MB' % (time.time() - T0, rss_mb))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

OUT = dict(lane='QW5_LENS_Q2', wave='2026-12-12', criteria_commit='f1bcbd0329',
           question='the QW5_Q2NEG F2K34 q2 = -0.02 member at the frozen SLACS/X-COP lensing estimator: does the q2 < 0 central charge lift f_DM(<R_E) toward 60.5%?',
           geometry=dict(zl=L.GEOM['zl'], zs=L.GEOM['zs'], Deff_Gpc=L.DEFF / L.GPC, L_Gpc=L.LPATH / L.GPC),
           constants=dict(G=L.G_SI, c=L.C_LIGHT, MSUN=L.MSUN, KPC=L.KPC, MPC=L.MPC, a0=L.A0),
           member=dict(family='F2K34', q2=-0.02, um_frac=L.UM_FRAC, cells=list(L.KEYS)),
           A0=A0, A0_pass=bool(a0_ok), A1=A1, A1_pass=bool(a1_ok), A2=A2, A2_pass=bool(a2_full),
           A3=A3, A3_pass=bool(a3_ok), A4=A4, A4_pass=bool(a4_ok), B=B, B_pass=bool(b_ok),
           P1=P1, P2=P2, P3=P3, P4=P4, P5=P5, P6=P6, S1=S1, S1_documented=bool(s1_ok),
           checks=all_checks, kappa_bg=L.FROZEN_KBG,
           seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2),
           termination='qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.',
           note='Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.')
(LANE / 'QW5LQ_lens.json').write_text(json.dumps(OUT, indent=1, default=float) + '\n')
(LANE / 'QW5LQ_LENS.out').write_text('\n'.join(LOG) + '\n')
print('written QW5LQ_lens.json and QW5LQ_LENS.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
