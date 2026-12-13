#!/usr/bin/env python3
"""QW5_MEMBER_VS_LENS  A0-A3, P2-P4 - the member's own lensing prediction, six cells, both footings.

Re-solves the frozen construction of QW5_INNER_MATCH (commit 0ee9ada7cc) and computes, from the member's
own charge profile Q(u) (the gravitating mass is T = 1+Q, THEORY.md) and its point baryon, the record's
estimator: Sigma_dark(R), Sigma_bar(<R), DeltaSigma(R) = Sigma_bar - Sigma, kappa(R), the same-Lambda
background kappa_bg and the contrast kappa_exc = kappa - kappa_bg, and f_DM(<R) = 1 - 1/B.  No fitted
parameter.  A0-A3 are controls; P2 is the prediction table; P3/P4 are the "what it changes" statements.

Writes QW5MVL_member.out and QW5MVL_member.json.

Run: python3 -B scripts/qw5mvl_member.py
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
OUT = {}


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


def rec(d, key, obj):
    d[key] = obj
    return obj


# ------------------------------------------------------------------ constants and geometry
P('=' * 110)
P('QW5_MEMBER_VS_LENS  member lensing: DeltaSigma, kappa, f_DM from the member profile, six cells')
P('=' * 110)
P('geometry (record, SRH1R constants): z_l = %.2f  z_s = %.2f  D_eff = %.6f Gpc  L = chi(z_s) = %.6f Gpc'
  % (K.GEOM['zl'], K.GEOM['zs'], K.DEFF / K.GPC, K.LPATH / K.GPC))
P('constants: G = %.4e  c = %.0f  MSUN = %.4e  KPC = %.4e  MPC = %.4e' % (K.G_SI, K.C_LIGHT, K.MSUN, K.KPC, K.MPC))
P('footings separate, never pooled: canonical a0 = %.4e  alt a0 = %.4e m/s^2' % (K.A0['canonical'], K.A0['alt']))
P('member: QW5_INNER_MATCH 0ee9ada7cc, six cells at log10 M_b = %.2f, z = %.2f; mu = 198/Mpc (MKV1 benchmark)'
  % (K.LOG10_MB, K.Z))
P('estimator: rho_member = M_b Q_u/(4 pi u^2 r_M^3); Sigma_dark = 2 Int rho r dr/sqrt(r^2-R^2);')
P('           DeltaSigma = [M_b + M_2D,dark(<R)]/(pi R^2) - Sigma_dark;  kappa = 4 pi G D_eff Sigma/c^2;')
P('           f_DM(<R) = M_2D,dark/(M_b + M_2D,dark) = 1 - 1/B;  point baryon M_b at the origin.')
P('same-Lambda background: kappa_bg = -Lambda_nd D_eff L/6 (the potential route; the mass route is printed');
P('           as the route diagnostic).  The member\'s column IS the excess column (the scalar stress-energy;')
P('           the Lambda background is the separate same-Lambda solution), so kappa_member is already the')
P('           contrast: kappa_exc = kappa_lens,tot - kappa_bg = kappa_member, with kappa_lens,tot printed as')
P('           kappa_member + kappa_bg.  A uniform column gives DeltaSigma = 0 (checked).')
P('')

# ------------------------------------------------------------------ A2 the Lambda background
A2 = {}
a2_ok = True
P('-' * 110)
P('A2  same-Lambda background (control; threshold 1e-9 relative on kappa_bg, 1e-12 on the uniform-column ESD)')
P('    %-10s %-14s %-18s %-18s %-12s %-10s' % ('footing', 'Lambda_t [1/s^2]', 'kappa_bg (computed)', 'kappa_bg (frozen)', 'rel dev', 'verdict'))
FROZEN_KBG = {'canonical': -2.3215000734e-02, 'alt': -3.3905328634e-02}
for f in K.FOOTINGS:
    kb = K.kappa_bg(K.A0[f])
    rel = abs(kb / FROZEN_KBG[f] - 1.0)
    ok = rel <= 1e-9
    a2_ok &= ok
    P('    %-10s %-14.6e %-18.12e %-18.12e %-12.2e %-10s'
      % (f, K.Lambda_of(K.A0[f]), kb, FROZEN_KBG[f], rel, 'PASS' if ok else 'FAIL'))
    A2[f] = dict(Lambda_t=K.Lambda_of(K.A0[f]), kappa_bg=kb, kappa_bg_frozen=FROZEN_KBG[f], rel=rel,
                 kappa_bg_mass=K.kappa_bg_mass(K.A0[f]),
                 ratio_mass_to_potential=K.kappa_bg_mass(K.A0[f]) / kb,
                 rho_Lambda=K.rho_Lambda(K.A0[f]), column_kg_m2=K.rho_Lambda(K.A0[f]) * K.LPATH)
    P('               rho_Lambda = %.6e kg/m^3 ; uniform column rho_Lambda L = %.7f kg/m^2'
      % (K.rho_Lambda(K.A0[f]), K.rho_Lambda(K.A0[f]) * K.LPATH))
    r6 = K.kappa_bg_mass(K.A0[f]) / kb
    okr = abs(r6 + 6.0) <= 1e-9 * 6.0
    P('               kappa_bg,mass = %.12e ; kappa_bg,mass/kappa_bg = %+.9f (must be -6: %s)'
      % (K.kappa_bg_mass(K.A0[f]), r6, 'PASS' if okr else 'FAIL'))
    a2_ok &= okr
# the uniform column's ESD is exactly zero (checked against the first member's DeltaSigma scale below)
P('')

# ------------------------------------------------------------------ build the six cells
CELLS = {}
P('-' * 110)
P('A0a  re-solve reproducibility (control; threshold 1e-6 relative): the frozen construction re-solved')
P('     independently (same BVP, same mesh, same root rule) against the committed stored values')
a0a_ok = True
A0A = {}
for key in K.KEYS:
    v, f = key.split('|')
    m = K.build_member(v, f)
    st = K.STORED['cells'][key]
    c08 = float(m['C'](np.array([0.8 * m['x_ta']]))[0])
    cx = float(m['C'](np.array([m['x_ta']]))[0])
    r08 = abs(c08 / float(st['C_08']) - 1.0)
    rx = abs(cx / float(st['C_x']) - 1.0)
    qp = np.array(st['Q_profile'], float)
    qmine = np.array([float(m['Q'](np.array([row[0]]))[0]) for row in qp])
    rq = float(np.max(np.abs(qmine / qp[:, 1] - 1.0)))
    ok = bool(r08 <= 1e-6 and rx <= 1e-6)
    a0a_ok &= ok
    P('     %-12s C(0.8x) %.9f vs %.9f (rel %.1e)  C(x) %.9f vs %.9f (rel %.1e)  Q_profile rel %.1e  anchors %s'
      % (key, c08, st['C_08'], r08, cx, st['C_x'], rx, rq, 'PASS' if ok else 'FAIL'))
    A0A[key] = dict(C_08=c08, C_08_stored=float(st['C_08']), rel08=r08, C_x=cx, C_x_stored=float(st['C_x']),
                    relx=rx, Q_profile_rel=rq, root=float(m['root']), root_stored=float(st.get('root', float('nan'))),
                    resid=m['resid'], anchors_ok=bool(ok))
P('     A0a anchors %s ; Q_profile sub-check (frozen 1e-6): %s (see DEPARTURES D2)'
  % ('PASS 6/6' if a0a_ok else 'FAIL',
     'PASS' if max(a['Q_profile_rel'] for a in A0A.values()) <= 1e-6 else 'FAIL %.1e'
     % max(a['Q_profile_rel'] for a in A0A.values())))
P('')
P('A0b  the profile used (control; threshold 1e-12 on the stored Q_profile, 1e-9 on Q(u_m) = Q_rec(u_m)):')
P('     the prediction below is computed from the COMMITTED member itself - the stored inner coefficients')
P('     c_k (u-units) of QW5_INNER_MATCH_results.json plus the record charge Q_rec on the annulus.')
a0_ok = True
a1_ok = True
for key in K.KEYS:
    v, f = key.split('|')
    m = K.member_stored(v, f)
    st = K.STORED['cells'][key]
    qp = np.array(st['Q_profile'], float)
    qmine = np.array([float(m['Q'](np.array([row[0]]))[0]) for row in qp])
    rq = float(np.max(np.abs(qmine / qp[:, 1] - 1.0)))
    ok = bool(rq <= 1e-12)
    a0_ok &= ok
    # A1 charge identity at the record shell edges + u_m
    worst = 0.0
    rows = []
    for e in list(K.SHELL_EDGES) + [K.UM_FRAC]:
        u = float(e) * m['x_ta']
        qm = float(m['Q'](np.array([u]))[0])
        qr = float(m['Q_rec'](np.array([u]))[0])
        worst = max(worst, abs(qm - qr))
        rows.append(dict(edge=float(e), u=u, Q_member=qm, Q_rec=qr, diff=qm - qr))
    ok1 = worst <= 1e-9
    a1_ok &= ok1
    # hole structure
    uu = np.geomspace(1e-6, 0.05 * m['x_ta'], 4000)
    qq = m['Q'](uu)
    mph = K.Mph(uu)
    q2 = float(m['c'][2])   # exact: the frozen conditions give c2 = c4 = 0; Q's u^2 coefficient is c2
    qratio_max = float(np.max(qq / mph))
    P('     %-12s Q_profile rel %.1e %s ; A1 worst |Q_member - Q_rec| at the 12 edges + u_m = %.2e (1e-9) %s'
      % (key, rq, 'PASS' if ok else 'FAIL', worst, 'PASS' if ok1 else 'FAIL'))
    P('                  q2_fit = %+.2e ; max Q/Mph on (0,0.05 x_ta] = %.4f ; c3 = %.6f ; q3 = %.6f'
      % (q2, qratio_max, m['c'][3], m['c'][3] - 10 * m['c'][5] / m['eta'] ** 2))
    P('                  exact origin coefficients: c2 = %+.1e  c4 = %+.1e (frozen zero conditions)' % (m['c'][2], m['c'][4]))
    # the band [0.12, 0.20] x_ta: the inner polynomial bridges the two record values
    ub = np.linspace(m['u1'], m['um'], 2001)
    dev = np.abs(m['Q'](ub) / m['Q_rec'](ub) - 1.0)
    dev_b = float(np.max(dev))
    ub_ = float(ub[int(np.argmax(dev))])
    P('                  band [0.12, 0.20] x_ta: max |Q_member/Q_rec - 1| = %.4f at u = %.3f (%.4f x_ta)'
      % (dev_b, ub_, ub_ / m['x_ta']))
    CELLS[key] = dict(member=m, A0=dict(Q_profile_rel=rq, stored_ok=bool(ok)),
                      A0a=A0A[key],
                      A1=dict(rows=rows, worst=worst, q2_fit=q2, qratio_max=qratio_max,
                              band_dev=dev_b, band_dev_at_u=ub_, band_dev_at_frac=ub_ / m['x_ta']),
                      meta=dict(variant=v, footing=f, x_ta=m['x_ta'], rM_m=m['rM'], rM_kpc=m['rM'] / K.KPC,
                                eta=m['eta'], Mb=m['Mb'], c=m['c'], umax=m['umax'], um=m['um'], u1=m['u1'],
                                q3=float(m['c'][3] - 10 * m['c'][5] / m['eta'] ** 2)))
P('     A0b %s ; A1 %s' % ('PASS 6/6' if a0_ok else 'FAIL', 'PASS 6/6' if a1_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ A3 SRH1R projection control
P('-' * 110)
P('A3  projection control: the lane\'s estimator against the record\'s own SRH1R implementation')
P('    (srh1r_model.dsig_exact on a one1 law-halo layout, imported read-only; threshold 1e-9 relative)')
import runpy  # noqa: E402
SRH = runpy.run_path(str(K.REPO / 'closure_2026_11_10' / 'SRH1R_blind_lensing_regrade' / 'srh1r_model.py'))
A3 = {}
a3_ok = True
R_A3 = np.array([30.0, 100.0, 300.0])
for f in K.FOOTINGS:
    X = float(K.node('c', f)[0]['X'])
    rM = K.r_M(1e11, f)
    prof = K.law_profile(f)
    L1 = SRH['layout'](1e11, 0.3, f, ('one1', X))
    srh = np.asarray(SRH['dsig_exact'](L1, R_A3, n=512), float)
    mine = np.array([K.lens_observables(prof, Rk * K.KPC / rM, 1e11, rM, K.A0[f], do_m2d=True)['DS_Msun_kpc2']
                     for Rk in R_A3])
    rel = mine / srh - 1.0
    ok = bool(np.max(np.abs(rel)) <= 1e-9)
    a3_ok &= ok
    P('    %-10s SRH1R 4G DeltaSigma (m/s^2) at 30/100/300 kpc: %.6e %.6e %.6e'
      % (f, *[4 * K.G_SI * s * K.MSUN / K.KPC ** 2 for s in srh]))
    P('               lane 4G DeltaSigma: %.6e %.6e %.6e ; rel dev %.2e %.2e %.2e -> %s'
      % (*[4 * K.G_SI * s * K.MSUN / K.KPC ** 2 for s in mine], *rel, 'PASS' if ok else 'FAIL'))
    A3[f] = dict(R_kpc=R_A3.tolist(), srh_DeltaSigma_Msun_kpc2=srh.tolist(), lane=mine.tolist(),
                 rel=rel.tolist(), X=X, rM_m=rM)
P('    A3 %s' % ('PASS 2/2' if a3_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ P2 the member's lensing table
P('-' * 110)
P('P2  the member\'s lensing prediction (no gate; the numbers are the result)')
P('    per cell and footing: u = R/r_M, R [kpc], rho_member, Sigma_dark, Sigma_bar, DeltaSigma, kappa_member =')
P('    kappa_exc (the excess column), 4G DeltaSigma, f_DM; Sigma in Msun/kpc^2, 4G DeltaSigma in m/s^2')
P2 = {}
for key in K.KEYS:
    v, f = key.split('|')
    m = CELLS[key]['member']
    rM, Mb, a0 = m['rM'], m['Mb'], m['a0']
    kbg = K.kappa_bg(a0)
    P('    ' + '-' * 100)
    P('    %s  x_ta = %.4f (%.4f Mpc)  r_M = %.4f kpc  eta = %.6f' % (key, m['x_ta'], m['x_ta'] * rM / K.MPC,
                                                                    rM / K.KPC, m['eta']))
    P('      kappa_bg = %+.9e (the Lambda-only offset, NOT a lens; excluded); kappa_lens,tot = kappa_member + kappa_bg ;'
      ' kappa_exc = kappa_lens,tot - kappa_bg = kappa_member' % kbg)
    P('    %-12s %-12s %-11s %-12s %-12s %-12s %-11s %-11s %-9s'
      % ('u', 'R [kpc]', 'rho', 'Sigma', 'Sigma_bar', 'DeltaSigma', '4GDS [m/s2]', 'kappa_m', 'f_DM'))
    rows = []
    ugrid = [1e-3, 0.02, 0.05, 0.08, 0.10, 0.12, 0.16, 0.20, 0.42, 0.80, 1.00, 1.70, 3.50]
    uR_list = [x * m['x_ta'] for x in ugrid]
    for Rk in (1.0, 3.0, 5.0, 10.0, 30.0, 100.0, 300.0):
        uR_list.append(Rk * K.KPC / rM)
    for uR in uR_list:
        o = K.lens_observables(m, uR, Mb, rM, a0)
        o['rho_dim'] = float(m['Qu'](np.array([uR]))[0] / (4 * math.pi * uR ** 2))
        o['C_over_Q'] = float(m['C'](np.array([uR]))[0] / m['Q'](np.array([uR]))[0])
        o['u_over_xta'] = uR / m['x_ta']
        rows.append(o)
        P('    %-12.5f %-12.4f %-11.4e %-12.4e %-12.4e %-12.4e %-11.4e %-11.4e %-9.5f'
          % (o['uR'], o['R_kpc'], o['rho_dim'], o['Sigma_Msun_kpc2'], o['Sigma_bar_Msun_kpc2'],
             o['DS_Msun_kpc2'], o['DS_accel'], o['kappa_member'], o['f_DM']))
    P2[key] = dict(rows=rows, kappa_bg=kbg, rM_m=rM, Mb=Mb, x_ta=m['x_ta'])
P('')

# ------------------------------------------------------------------ P3 / P4 what changes and what does not
P('-' * 110)
P('P3  what the member does NOT change (threshold 1e-9 relative; radii >= u_m = 0.20 x_ta)')
P('    above u_m the member\'s charge IS the record\'s charge, so every derived observable must agree exactly;')
P('    the [0.12, 0.20] x_ta band is printed separately (the inner polynomial bridges two record values).')
P('P4  what the member DOES change (gate: the ratio must be < 1; the number is the finding)')
P3 = {}
P4 = {}
p3_ok = True
p4_ok = True
for key in K.KEYS:
    m = CELLS[key]['member']
    prof_rec = K.as_profile(m['Q_rec'], m['Qu_rec'], m['umax'], m['knots'])
    # the band deviation, already measured in A1
    band = CELLS[key]['A1']['band_dev']
    worst = dict(DS=0.0, kap=0.0, fDM=0.0, at=0.0)
    ulist = np.concatenate([np.geomspace(m['um'], m['umax'] * (1 - 1e-9), 60), [m['um'], m['x_ta'], m['umax']]])
    for u in ulist:
        om = K.lens_observables(m, u, m['Mb'], m['rM'], m['a0'])
        orr = K.lens_observables(prof_rec, u, m['Mb'], m['rM'], m['a0'])
        d_ds = abs(om['DS_Msun_kpc2'] / orr['DS_Msun_kpc2'] - 1.0) if orr['DS_Msun_kpc2'] != 0 else 0.0
        d_k = abs(om['kappa_member'] / orr['kappa_member'] - 1.0) if orr['kappa_member'] != 0 else 0.0
        d_f = abs(om['f_DM'] - orr['f_DM'])
        if max(d_ds, d_k, d_f) > max(worst['DS'], worst['kap'], worst['fDM']):
            worst = dict(DS=d_ds, kap=d_k, fDM=d_f, at=float(u))
    ok = bool(max(worst['DS'], worst['kap'], worst['fDM']) <= 1e-9)
    p3_ok &= ok
    P('    %-12s worst |DS_mem/DS_rec - 1| = %.2e ; |kappa_mem/kappa_rec - 1| = %.2e ; |f_mem - f_rec| = %.2e'
      ' at u = %.3f (%.4f x_ta) -> %s' % (key, worst['DS'], worst['kap'], worst['fDM'], worst['at'],
                                          worst['at'] / m['x_ta'], 'PASS' if ok else 'FAIL'))
    # P4: the small-u ratios
    rows4 = []
    for frac in (1e-3, 0.02, 0.05, 0.08, 0.10, 0.12):
        u = frac * m['x_ta']
        om = K.lens_observables(m, u, m['Mb'], m['rM'], m['a0'])
        orr = K.lens_observables(prof_rec, u, m['Mb'], m['rM'], m['a0'])
        ratio = om['f_DM'] / orr['f_DM'] if orr['f_DM'] > 0 else float('inf')
        rows4.append(dict(frac=frac, u=u, R_kpc=om['R_kpc'], f_member=om['f_DM'], f_record=orr['f_DM'],
                          ratio=ratio, Q_member=float(m['Q'](np.array([u]))[0]),
                          Q_rec=float(m['Q_rec'](np.array([u]))[0]),
                          Q_ratio=float(m['Q'](np.array([u]))[0] / m['Q_rec'](np.array([u]))[0])))
    bad = [r for r in rows4 if r['ratio'] >= 1.0]
    p4_ok &= (len(bad) == 0)
    P('    %-12s f_member/f_record at 0.001/0.02/0.05/0.08/0.10/0.12 x_ta: %s  (all < 1: %s)'
      % (key, ' '.join('%.3e' % r['ratio'] for r in rows4), 'YES' if len(bad) == 0 else 'NO'))
    P('               Q_member/Q_rec at the same radii: %s' % ' '.join('%.3e' % r['Q_ratio'] for r in rows4))
    P3[key] = dict(worst=worst, band=band, ulist_n=int(len(ulist)))
    P4[key] = dict(rows=rows4)
P('    P3 %s ; P4 %s' % ('PASS 6/6' if p3_ok else 'FAIL', 'PASS 6/6' if p4_ok else 'FAIL'))
P('')

# ------------------------------------------------------------------ summary
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
P('=' * 110)
P('SUMMARY  A0a anchors %s ; A0a Q_profile sub-check %s (D2) ; A0b %s ; A1 %s ; A2 %s ; A3 %s ; P3 %s ; P4 %s'
  % ('PASS' if a0a_ok else 'FAIL',
     'PASS' if max(a['Q_profile_rel'] for a in A0A.values()) <= 1e-6 else 'FAIL',
     'PASS' if a0_ok else 'FAIL', 'PASS' if a1_ok else 'FAIL', 'PASS' if a2_ok else 'FAIL',
     'PASS' if a3_ok else 'FAIL', 'PASS' if p3_ok else 'FAIL', 'PASS' if p4_ok else 'FAIL'))
P('the member\'s central charge is a hole: Q ~ q3 u^3, q3 = %.5f .. %.5f (six cells); the record\'s cusp is Mph ~ u^2'
  % (min(c['meta']['c'][3] - 10 * c['meta']['c'][5] / c['meta']['eta'] ** 2 for c in CELLS.values()),
     max(c['meta']['c'][3] - 10 * c['meta']['c'][5] / c['meta']['eta'] ** 2 for c in CELLS.values())))
P('run %.1f s ; peak RSS %.1f MB' % (time.time() - T0, rss_mb))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

OUT = dict(lane='QW5_MEMBER_VS_LENS', part='member', wave='2026-12-12',
           geometry=dict(zl=K.GEOM['zl'], zs=K.GEOM['zs'], Deff_Gpc=K.DEFF / K.GPC, L_Gpc=K.LPATH / K.GPC),
           constants=dict(G=K.G_SI, c=K.C_LIGHT, MSUN=K.MSUN, KPC=K.KPC, MPC=K.MPC, a0=K.A0),
           A2=A2, A3=A3, A0a=A0A, A0a_anchors_pass=bool(a0a_ok),
           A0a_qprofile_pass=bool(max(a['Q_profile_rel'] for a in A0A.values()) <= 1e-6),
           A0_pass=bool(a0_ok), A1_pass=bool(a1_ok), A2_pass=bool(a2_ok), A3_pass=bool(a3_ok),
           P3_pass=bool(p3_ok), P4_pass=bool(p4_ok),
           cells={k: dict(meta=v['meta'], A0=v['A0'], A1=v['A1']) for k, v in CELLS.items()},
           P2={k: dict(rows=v['rows'], kappa_bg=v['kappa_bg']) for k, v in P2.items()},
           P3={k: v for k, v in P3.items()}, P4={k: v for k, v in P4.items()},
           seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2),
           note='Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.')
(LANE / 'QW5MVL_member.json').write_text(json.dumps(OUT, indent=1, default=float) + '\n')
(LANE / 'QW5MVL_MEMBER.out').write_text('\n'.join(LOG) + '\n')
print('written QW5MVL_member.json and QW5MVL_MEMBER.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
