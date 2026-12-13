#!/usr/bin/env python3
"""QW6_SLACS_SERSIC_IMF - f_DM(<R_E) for the 70 SLACS lenses, per footing, per IMF, per arm.

Arms (never pooled):  S  the extended-baryon law (Sersic n = 1/2.5/4/6, Hernquist), spherical, constant mu
                      N1 the same charge with the N1 mu_eff(rho_c) stiffness (f_DM identical by construction)
                      AC adiabatic contraction (Mo-Mao-White) from z_form = 2/3/4, R_e,i = R_e,f (1+z)
                      R  the record's own fitted phantom Mph in the extended-baryon denominator (DIAGNOSTIC)

Data: the committed Auger+2009 table, f_DM,obs = 1 - F  (60.5% Chabrier / 31.0% Salpeter).
Targets: Salpeter 31.0%, Chabrier 60.5%, IMF identity 1 - (1-0.310)/1.75 = 60.57%.

Runs from the lane folder:  python3 scripts/qw6ssi_lens.py > QW6SSI_LENS.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw6ssi_common as K

T0 = time.time()
LANE = Path(__file__).resolve().parent.parent
S, SHA = K.Q5.slacs_lenses()
N = len(S)
PROFILES = ('n1', 'n2p5', 'n4', 'n6', 'hern')
profs = {nm: K.make_profile(nm) for nm in PROFILES}


def hdr(s):
    print('\n' + '-' * 110)
    print(s)
    print('-' * 110)


def q(a, p):
    a = np.asarray(a, float)
    return float(np.percentile(a, p))


def stats(vals):
    return dict(med=float(np.median(vals)), lo=q(vals, 16), hi=q(vals, 84))


print('=' * 110)
print('QW6_SLACS_SERSIC_IMF  ·  f_DM(<R_E) for the 70 SLACS lenses on the extended baryon, per arm')
print('=' * 110)
print('data: real_research/data/slacs_auger2009_lenses.tsv  sha256 %s  N = %d' % (SHA, N))
print('f_DM,obs = 1 - F : median %.4f (Chabrier) / %.4f (Salpeter)  [frozen 0.605 / 0.310]'
      % (np.median([1 - d['Fc'] for d in S]), np.median([1 - d['Fs'] for d in S])))
print('targets: Salpeter %.4f ; Chabrier %.4f ; IMF identity 1-(1-0.310)/1.75 = %.7f' % (K.TARGET_SAL, K.TARGET_CHAB, K.TARGET_ID))
print('alpha_IMF premise 1.75 ; the table\'s own F_s/F_c median = %.4f (empirical diagnostic)'
      % float(np.median([d['Fs'] / d['Fc'] for d in S])))
print('footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2')

X = {foot: float(K.Q5.node('c', foot, 11.35)[0]['X']) for foot in K.FOOTINGS}
OUT = dict(meta=dict(lane='QW6_SLACS_SERSIC_IMF', criteria='45ba1f1648', n_lenses=N, sha256=SHA,
                     alpha_imf=K.ALPHA_IMF, targets=dict(salpeter=K.TARGET_SAL, chabrier=K.TARGET_CHAB,
                                                         identity=K.TARGET_ID)), arms={})

# ------------------------------------------------------------------ arm S
hdr('P1 arm S  the extended-baryon law (spherical, constant mu): f_DM(<R_E) medians over the 70 lenses')
print('  %-6s %-9s %-9s %-9s %-18s %-9s %-9s %-9s %s' %
      ('prof', 'footing', 'IMF', 'f_DM', '16-84', 'M_pred/M_E', 'target', 'gap', 'word'))
ARM = {}
FROZEN_FAMILY = ('n2p5', 'n4', 'n6', 'hern')
for nm in PROFILES:
    pr = profs[nm]
    for foot in K.FOOTINGS:
        for imf in K.IMFS:
            rows = [K.lens_fdm(d, foot, imf, pr, X[foot]) for d in S]
            f = stats([r['f_DM'] for r in rows])
            mp = stats([r['M_pred_over_ME'] for r in rows])
            tgt = K.TARGET_CHAB if imf == 'chabrier' else K.TARGET_SAL
            gap = f['med'] - tgt
            word = ('MATCH' if abs(gap) <= 0.05 else ('FAIL' if f['med'] < tgt / 10 else 'GAP'))
            tag = '' if nm in FROZEN_FAMILY else '   [n = 1 NOT in the frozen family: diagnostic only]'
            print('  %-6s %-9s %-9s %-9.5f %-18s %-9.4f %-9.4f %+9.5f %s%s'
                  % (nm, foot, imf, f['med'], '%.5f-%.5f' % (f['lo'], f['hi']), mp['med'], tgt, gap, word, tag))
            ARM['%s|%s|%s|S' % (nm, foot, imf)] = dict(f=f, m_pred_over_ME=mp, target=tgt, gap=gap, word=word,
                                                       per_lens=[r['f_DM'] for r in rows])
OUT['arms']['S'] = ARM

# ------------------------------------------------------------------ arm R (diagnostic)
hdr('P1r arm R (DIAGNOSTIC, not a prediction): the record\'s own fitted phantom Mph in the extended denominator')
print('  %-9s %-9s %-9s %-18s %-9s %-9s %s' % ('footing', 'IMF', 'f_DM', '16-84', 'M_pred/M_E', 'target', 'word'))
RARM = {}
for nm in ('n4',):
    pr = profs[nm]
    for foot in K.FOOTINGS:
        for imf in K.IMFS:
            rows = []
            for d in S:
                logMb = d['lMc'] if imf == 'chabrier' else d['lMs']
                Mb = 10.0 ** logMb
                rM = math.sqrt(K.G_SI * Mb * K.MSUN / K.A0[foot])
                Re_u = d['Re_V'] / (rM / K.KPC)
                umax = math.sqrt(X[foot] * (X[foot] + 1.0))
                Qf = lambda u, umax=umax, Xc=X[foot]: K.Mph(u, Xc)
                Quf = lambda u, umax=umax, Xc=X[foot]: np.where(np.asarray(u) <= umax,
                                                                np.asarray(u) / np.sqrt(0.25 + np.asarray(u) ** 2), 0.0)
                rows.append(K.fdm_from_charge(d, foot, imf, pr, Qf, Quf, umax))
            f = stats([r['f_DM'] for r in rows])
            mp = stats([r['M_pred_over_ME'] for r in rows])
            tgt = K.TARGET_CHAB if imf == 'chabrier' else K.TARGET_SAL
            gap = f['med'] - tgt
            word = ('MATCH' if abs(gap) <= 0.05 else ('FAIL' if f['med'] < tgt / 10 else 'GAP'))
            print('  %-9s %-9s %-9.5f %-18s %-9.4f %-9.4f %s'
                  % (foot, imf, f['med'], '%.5f-%.5f' % (f['lo'], f['hi']), mp['med'], tgt, word))
            RARM['%s|%s|R' % (foot, imf)] = dict(f=f, m_pred_over_ME=mp, target=tgt, gap=gap, word=word,
                                                 per_lens=[r['f_DM'] for r in rows])
OUT['arms']['R'] = RARM

# ------------------------------------------------------------------ arm AC
hdr('P4 arm AC  adiabatic contraction (Mo-Mao-White) from z_form = 2/3/4, n = 4, SEPARATE (never pooled)')
print('  %-9s %-9s %-5s %-9s %-18s %-9s %-9s %-9s %s' %
      ('footing', 'IMF', 'z_f', 'f_DM', '16-84', 'M_pred/M_E', 'target', 'gap', 'word'))
ACARM = {}
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        for zf in (2.0, 3.0, 4.0):
            rows = [K.ac_fdm(d, foot, imf, profs['n4'], X[foot], zf) for d in S]
            f = stats([r['f_DM'] for r in rows])
            mp = stats([r['M_pred_over_ME'] for r in rows])
            rat = stats([r['ratio_to_spherical'] for r in rows])
            tgt = K.TARGET_CHAB if imf == 'chabrier' else K.TARGET_SAL
            gap = f['med'] - tgt
            word = ('MATCH' if abs(gap) <= 0.05 else ('FAIL' if f['med'] < tgt / 10 else 'GAP'))
            print('  %-9s %-9s %-5.1f %-9.5f %-18s %-9.4f %-9.4f %+9.5f %s'
                  % (foot, imf, zf, f['med'], '%.5f-%.5f' % (f['lo'], f['hi']), mp['med'], tgt, gap, word))
            ACARM['%s|%s|%.0f|AC' % (foot, imf, zf)] = dict(f=f, m_pred_over_ME=mp, target=tgt, gap=gap,
                                                           word=word, ratio_to_spherical=rat,
                                                           per_lens=[r['f_DM'] for r in rows])
OUT['arms']['AC'] = ACARM

# ------------------------------------------------------------------ the identity residual and the verdicts
hdr('P3  the IMF identity residual per arm   (theory: |f_Chabrier - (1 - (1-f_Salpeter)/1.75)| <= 0.05)')
print('  %-22s %-9s %-10s %-10s %-10s %-12s %s' %
      ('arm', 'footing', 'f_Chabrier', 'f_Salpeter', 'identity', 'residual', 'verdict'))


def identity_block(prefix, tag):
    out = {}
    for foot in K.FOOTINGS:
        fc = prefix[foot]['chabrier']['f']['med']
        fs = prefix[foot]['salpeter']['f']['med']
        idv = 1.0 - (1.0 - fs) / K.ALPHA_IMF
        res = fc - idv
        v = 'CONSISTENT' if abs(res) <= 0.05 else 'INCONSISTENT'
        print('  %-22s %-9s %-10.5f %-10.5f %-10.5f %+10.5f %s' % (tag, foot, fc, fs, idv, res, v))
        out[foot] = dict(f_chabrier=fc, f_salpeter=fs, identity=idv, residual=res, verdict=v)
    return out


print('  -- the DATA themselves (the identity premise):')
print('  %-22s %-9s %-10.5f %-10.5f %-10.5f %+10.5f %s'
      % ('data (frozen medians)', 'both', 0.605, 0.310, K.TARGET_ID, 0.605 - K.TARGET_ID, 'the clause\'s 60.5% and the identity 60.57% agree to 0.0007'))
S_by_foot = {}
for foot in K.FOOTINGS:
    S_by_foot[foot] = {imf: ARM['n4|%s|%s|S' % (foot, imf)] for imf in K.IMFS}
OUT['identity'] = {'S_n4': identity_block(S_by_foot, 'S (Sersic n=4)')}
AC_by_foot = {}
for foot in K.FOOTINGS:
    AC_by_foot[foot] = {imf: ACARM['%s|%s|4|AC' % (foot, imf)] for imf in K.IMFS}
OUT['identity']['AC_z4'] = identity_block(AC_by_foot, 'AC (z_form = 4)')
R_by_foot = {}
for foot in K.FOOTINGS:
    R_by_foot[foot] = {imf: RARM['%s|%s|R' % (foot, imf)] for imf in K.IMFS}
OUT['identity']['R'] = identity_block(R_by_foot, 'R (diagnostic)')

# the Salpeter >= 20% bar and the most favourable member
hdr('P5  the frozen verdict tests: Salpeter >= 20% on both footings, and the identity target (60.57%)')
print('  arm S, most favourable profile per footing (Salpeter):')
for foot in K.FOOTINGS:
    best = max(((nm, ARM['%s|%s|salpeter|S' % (nm, foot)]['f']['med']) for nm in FROZEN_FAMILY), key=lambda x: x[1])
    print('    %-9s best %-6s f_DM(Salpeter) = %.5f  ->  %s 20%%' % (foot, best[0], best[1],
                                                                    'ABOVE' if best[1] >= 0.20 else 'BELOW'))
print('  arm AC (z_form = 2, 3, 4), Salpeter:')
for foot in K.FOOTINGS:
    vals = [ACARM['%s|salpeter|%.0f|AC' % (foot, zf)]['f']['med'] for zf in (2, 3, 4)]
    print('    %-9s f_DM(Salpeter) = %.5f .. %.5f  ->  %s 20%%'
          % (foot, min(vals), max(vals), 'ABOVE' if min(vals) >= 0.20 else 'BELOW'))
_mx = max(max(v['f']['med'] for k, v in ARM.items() if k.split('|')[0] in FROZEN_FAMILY),
          max(v['f']['med'] for v in ACARM.values()))
print('  identity target (60.57 per cent Chabrier): max over the frozen family and the AC arm = %.5f ; short by %.2f points'
      % (_mx, 100.0 * (K.TARGET_ID - _mx)))

# ------------------------------------------------------------------ per-lens table (primary arm)
hdr('P2  per-lens table (arm S, Sersic n = 4, canonical, Chabrier): R_E, u_E, R_e/r_M, f_DM, f_obs, M_pred/M_E')
print('  %-12s %-8s %-8s %-8s %-9s %-9s %-9s' % ('lens', 'R_E[kpc]', 'u_E', 'R_e/r_M', 'f_DM', 'f_obs', 'M/ME'))
rows = [K.lens_fdm(d, 'canonical', 'chabrier', profs['n4'], X['canonical']) for d in S]
for d, r in list(zip(S, rows))[:70]:
    print('  %-12s %-8.3f %-8.5f %-8.5f %-9.5f %-9.3f %-9.4f'
          % (d['name'], r['R_kpc'], r['uE'], r['Re_u'], r['f_DM'], 1 - d['Fc'], r['M_pred_over_ME']))
OUT['per_lens'] = [dict(name=d['name'], RE=d['RE'], uE=r['uE'], Re_u=r['Re_u'], f=r['f_DM'],
                        f_obs=1 - d['Fc'], M_pred_over_ME=r['M_pred_over_ME'], kappa=r['kappa'],
                        sigma_dark=r['sigma_dark'], sigma_bar=r['sigma_bar'])
                   for d, r in zip(S, rows)]

OUT['meta']['seconds'] = time.time() - T0
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'lens.json').write_text(json.dumps(OUT, indent=1, default=float))
print('\nrun %.1f s' % (time.time() - T0))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
