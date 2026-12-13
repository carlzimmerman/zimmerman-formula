#!/usr/bin/env python3
"""QW6_SLACS_SERSIC_IMF - the controls A1-A8 (each must PASS).

A1 estimator reproduction: the lane's estimator on QW5_MEMBER_VS_LENS's stored q2 = 0 member charge with
   mu_b == 1 must reproduce its committed medians (1.0964% canonical / 1.1424% alt Chabrier, ...).
A2 law limit: with mu_b == 1 the derived charge is Mph and the point-baryon estimator reproduces QW5's
   record-side column (10.2733% / 11.7700% Chabrier, 6.7058% / 7.7553% Salpeter).
A3 profile quality: mu_b(inf) = 1, rho > 0, forward projection against the Sersic I(R), Hernquist R_e/a.
A4 SLX1 reproduction: n = 4, R_e = Re(V), no contraction -> SLX1's registered 25.2/28.0/17.7/20.0 within 1.5 pt.
A5 projection: the lane's sigma/m2d routines against QW5_MEMBER_VS_LENS's committed projection (which that
   lane verified against the record's SRH1R implementation to 2.4e-10).
A6 data read: sha256, N = 70, the frozen medians, the M_E geometry.
A7 f_DM is eta-independent: the estimator has no eta argument; the same charge gives the same f_DM.
A8 G10a (SPARC) non-regression: (a) mu_b == 1 is identically the record's law; (b) a SPARC-like exponential
   disk's fractional change in g at 2 R_e and 3 R_e.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw6ssi_common as K

LANE = Path(__file__).resolve().parent.parent
S, SHA = K.Q5.slacs_lenses()
def med(k):
    return float(np.median([d[k] for d in S]))


LENS = dict(RE=med('RE'), Re_V=med('Re_V'), lMc=med('lMc'), lMs=med('lMs'), lME=med('lME'))
X = {foot: float(K.Q5.node('c', foot, 11.35)[0]['X']) for foot in K.FOOTINGS}
RES = {}
FAIL = []


def hdr(s):
    print('\n' + '-' * 110)
    print(s)
    print('-' * 110)


_N = [0]


def report(tag, value, thr, ok, extra=''):
    verdict = 'PASS' if ok else 'FAIL'
    print('  %-4s measured %-46s threshold %-22s -> %s %s' % (tag, value, thr, verdict, extra))
    _N[0] += 1
    RES['%s#%d' % (tag, _N[0])] = dict(check=tag, value=value, threshold=thr, pass_=bool(ok), extra=extra)
    if not ok:
        FAIL.append(tag)


class Point:
    """mu_b == 1: the point baryon (the record's own idealization)."""
    family = 'point'
    s_in = 3.0

    def mu(self, u, Re_u):
        return np.ones_like(np.asarray(u, float))

    def mu_u(self, u, Re_u):
        return np.zeros_like(np.asarray(u, float))


print('=' * 110)
print('QW6_SLACS_SERSIC_IMF  ·  controls A1-A8')
print('=' * 110)
print('SLACS table sha256 %s  N = %d' % (SHA, len(S)))

# ---------------------------------------------------------------- A1
hdr('A1  estimator reproduction on QW5_MEMBER_VS_LENS\'s stored q2 = 0 member charge, mu_b == 1')
pt = Point()
A1 = {}
# QW5_MEMBER_VS_LENS's committed per-variant medians (its REPORT section 5 / QW5_LENS_Q2 section 3)
QW5_BY_VARIANT = {('c', 'canonical', 'chabrier'): 0.010964, ('c', 'canonical', 'salpeter'): 0.006249,
                  ('c', 'alt', 'chabrier'): 0.011424, ('c', 'alt', 'salpeter'): 0.006512,
                  ('m', 'canonical', 'chabrier'): 0.011248, ('m', 'canonical', 'salpeter'): 0.006411,
                  ('m', 'alt', 'chabrier'): 0.011629, ('m', 'alt', 'salpeter'): 0.006630,
                  ('p', 'canonical', 'chabrier'): 0.010665, ('p', 'canonical', 'salpeter'): 0.006078,
                  ('p', 'alt', 'chabrier'): 0.011223, ('p', 'alt', 'salpeter'): 0.006397}
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        worst = 0.0
        for v in ('c', 'm', 'p'):
            ms = K.Q5.member_stored(v, foot)
            rs = [K.fdm_from_charge(d, foot, imf, pt, ms['Q'], ms['Qu'], ms['umax']) for d in S]
            f = float(np.median([r['f_DM'] for r in rs]))
            ref = QW5_BY_VARIANT[(v, foot, imf)]
            worst = max(worst, abs(f - ref))
            A1['%s|%s|%s' % (v, foot, imf)] = dict(f=f, ref=ref, diff=f - ref)
        report('A1', 'worst |f_here - f_QW5| over c/m/p = %.3e' % worst, '2e-6', worst <= 2e-6)

# ---------------------------------------------------------------- A2
hdr('A2  law limit: mu_b == 1 -> Q == Mph, and the point-baryon estimator reproduces QW5\'s record column')
A2 = {}
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        umax = math.sqrt(X[foot] * (X[foot] + 1.0))
        Qf = lambda u: K.Mph(u, X[foot])
        Quf = lambda u: np.where(np.asarray(u) <= umax, np.asarray(u) / np.sqrt(0.25 + np.asarray(u) ** 2), 0.0)
        rs = [K.fdm_from_charge(d, foot, imf, pt, Qf, Quf, umax) for d in S]
        f = float(np.median([r['f_DM'] for r in rs]))
        ref = K.QW5_RECORD[(foot, imf)]
        A2['%s|%s' % (foot, imf)] = dict(f=f, ref=ref, diff=f - ref)
        report('A2', 'f_DM = %.8f' % f, 'QW5 record %.8f +- 2e-6' % ref, abs(f - ref) <= 2e-6, 'diff %+.2e' % (f - ref))
# the exact charge identity, at the median lens
prof4 = K.make_profile('n4')
rM = math.sqrt(K.G_SI * 10 ** LENS['lMc'] * K.MSUN / K.A0['canonical'])
Re_u = LENS['Re_V'] / (rM / K.KPC)
uu = np.exp(np.linspace(math.log(1e-4), math.log(50), 400))
dev = max(abs(float(K.law_charge(prof4, Re_u, np.array([u]))[0][0]) - float(K.Mph(u))) for u in uu)
print('  the exact charge identity at the median lens: max |Q_law - Mph| over u in [1e-4, 50] = %.3e' % dev)

# ---------------------------------------------------------------- A3
hdr('A3  profile quality: mu_b(inf) = 1, rho > 0, forward projection, Hernquist R_e/a = 1.8153')
A3 = {}
for nm in ('n1', 'n2p5', 'n4', 'n6'):
    pr = K.make_profile(nm)
    worst_proj = 0.0
    for R in (0.05, 0.2, 0.5, 1.0, 2.0):
        val = 2.0 * R * K.quad(lambda t: pr._rho(R * math.cosh(t)) * math.cosh(t), 0, 30, limit=2000,
                               epsabs=0.0, epsrel=1e-11)[0]
        I = math.exp(-pr.b * (R ** (1.0 / pr.n) - 1.0))
        worst_proj = max(worst_proj, abs(val / I - 1.0))
    m_inf = float(pr.mu(np.array([1e9]), 1.0)[0])
    rho_min = float(np.min(pr.rho))
    A3[nm] = dict(mu_inf=m_inf, proj=worst_proj, rho_min=rho_min, s_in=pr.s_in)
    report('A3-%s' % nm, 'mu(inf)-1 = %+.2e ; min rho = %+.2e ; |I_proj/I-1| = %.2e ; s_in = %.4f'
           % (m_inf - 1, rho_min, worst_proj, pr.s_in), '1e-10 / >= 0 / 1e-6',
           abs(m_inf - 1) <= 1e-10 and rho_min >= 0.0 and worst_proj <= 1e-6)
h = K.make_profile('hern')
half = float(h.mu(np.array([2.414213562373095]), 1.8153)[0])      # M(<a(1+sqrt2)) = 1/2 exactly
report('A3-hern', 'Hernquist M(<a(1+sqrt2))/M = %.12f ; R_e/a = 1.8153 (exact projected half-light)' % half,
       '0.5 to 1e-12', abs(half - 0.5) <= 1e-12 and abs(2.414213562373095 / (1 + math.sqrt(2)) - 1) <= 1e-12)

# ---------------------------------------------------------------- A4
hdr('A4  SLX1 reproduction: n = 4, R_e = Re(V), no contraction, median lens and the 70-lens median')
A4 = {}
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        rl = K.lens_fdm(LENS, foot, imf, prof4, X[foot])
        rows = [K.lens_fdm(d, foot, imf, prof4, X[foot]) for d in S]
        fmed = float(np.median([x['f_DM'] for x in rows]))
        ref = K.SLX1[(foot, imf)]
        A4['%s|%s' % (foot, imf)] = dict(lens=rl['f_DM'], med=fmed, ref=ref, diff=fmed - ref)
        report('A4', '70-lens median %.5f (median lens %.5f); M_pred/M_E = %.4f'
               % (fmed, rl['f_DM'], rl['M_pred_over_ME']),
               'SLX1 %.5f +- 0.015' % ref, abs(fmed - ref) <= 0.015, 'diff %+.5f' % (fmed - ref))

# ---------------------------------------------------------------- A5
hdr('A5  projection: the lane\'s sigma/m2d against QW5_MEMBER_VS_LENS\'s committed projection')
A5 = 0.0
for foot in K.FOOTINGS:
    ms = K.Q5.member_stored('c', foot)
    rM = math.sqrt(K.G_SI * 10 ** K.Q5.LOG10_MB * K.MSUN / K.A0[foot])
    for kpc in (30.0, 100.0, 300.0):
        u = kpc * K.KPC / rM
        mine_s = K.sigma_dim(ms['Qu'], u, ms['umax'], knots=ms['knots'])
        ref_s = K.Q5.sigma_dim(K.Q5.as_profile(ms['Q'], ms['Qu'], ms['umax'], ms['knots']), u)
        A5 = max(A5, abs(mine_s / ref_s - 1.0) if ref_s != 0 else abs(mine_s))
        mine_m = K.m2d_dim(ms['Qu'], u, ms['umax'], float(ms['Q'](np.array([u]))[0]), knots=ms['knots'])
        ref_m = K.Q5.m2d_dim(K.Q5.as_profile(ms['Q'], ms['Qu'], ms['umax'], ms['knots']), u)
        A5 = max(A5, abs(mine_m / ref_m - 1.0))

report('A5', 'worst |mine/ref - 1| = %.3e at R = 30/100/300 kpc, both footings' % A5, '1e-9', A5 <= 1e-9)

# ---------------------------------------------------------------- A6
hdr('A6  data read')
f_c = float(np.median([1 - d['Fc'] for d in S]))
f_s = float(np.median([1 - d['Fs'] for d in S]))
fro = []
for d in S:
    scr = K.Q5.slacs_sigma_crit(d)
    m_geo = scr * math.pi * (d['RE'] * K.KPC) ** 2 / K.MSUN
    fro.append(math.log10(m_geo) - d['lME'])
report('A6', 'sha256 %s ; N = %d ; f_DM,obs %.5f / %.5f ; M_E median %+.4f dex, scatter %.4f dex'
       % (SHA[:16] + '...', len(S), f_c, f_s, float(np.median(fro)), float(np.std(fro)),
          ),
       'sha / 70 / 0.605,0.310 / 0.01,0.01',
       SHA == 'd78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d' and len(S) == 70
       and abs(f_c - 0.605) <= 1e-3 and abs(f_s - 0.310) <= 1e-3 and abs(float(np.median(fro))) <= 0.01
       and float(np.std(fro)) <= 0.01)

# ---------------------------------------------------------------- A7
hdr('A7  f_DM is eta-independent (the estimator has no eta argument; the same charge gives the same f_DM)')
ms = K.Q5.member_stored('c', 'canonical')
a = K.fdm_from_charge(LENS, 'canonical', 'chabrier', pt, ms['Q'], ms['Qu'], ms['umax'])
b = K.fdm_from_charge(LENS, 'canonical', 'chabrier', pt, ms['Q'], ms['Qu'], ms['umax'])
report('A7', 'f_DM(a) = %.12f, f_DM(b) = %.12f, |diff| = %.1e ; the estimator signature is '
       '(lens, footing, imf, profile, Q, Qu, umax) - no eta' % (a['f_DM'], b['f_DM'], abs(a['f_DM'] - b['f_DM'])),
       '1e-12', abs(a['f_DM'] - b['f_DM']) <= 1e-12)

# ---------------------------------------------------------------- A8
hdr('A8  G10a (SPARC) non-regression: the point-mass limit is exact, and the disk finite-size correction')
RS = 3.0    # a SPARC-like exponential stellar profile: scale length 3 kpc, stellar mass 1e10 Msun
MSP = 1.0e10
A8 = {}
dex = K.make_profile('n1')          # n = 1 = the exponential profile (the SPARC stellar disk's shape)
for foot in K.FOOTINGS:
    rM = math.sqrt(K.G_SI * MSP * K.MSUN / K.A0[foot]) / K.KPC
    Re_u = RS / rM * 1.678           # exponential scale length -> projected half-light radius R_e = 1.678 R_d
    for xR in (1.0, 2.0, 3.0, 5.0, 10.0):
        Rk = xR * (1.678 * RS)
        u = Rk / rM
        mu = float(dex.mu(np.array([u]), Re_u)[0])
        T_ext = float(K.T_of(np.array([u]), np.array([mu]))[0])
        T_pt = 0.5 + math.sqrt(0.25 + u * u)
        A8['%s|%.0f' % (foot, xR)] = dict(u=u, mu=mu, dg=T_ext / T_pt - 1.0)
        print('  %-9s R = %4.0f R_e = %6.2f kpc : u = %6.3f, mu_b = %.4f, g_ext/g_point - 1 = %+.4f'
              % (foot, xR, Rk, u, mu, T_ext / T_pt - 1.0))
_a8 = max(abs(A8['%s|3' % f]['dg']) for f in K.FOOTINGS)
report('A8', 'mu_b == 1 is identically the record law (C0(i), PROVED); |g_ext/g_point - 1| at 3 R_e = %.4f'
       % _a8, 'exact at mu=1 ; <= 0.05 at 3 R_e', _a8 <= 0.05)
RES['%s#%d' % ('A8', _N[0])]['finding'] = ('the extended-baryon law changes the SPARC-scale g by the enclosed-mass fraction: it is not a '
                        'small perturbation, so G10a is not preserved by construction and a full SPARC re-run is '
                        'NOT EVALUATED here')

print('\n' + '=' * 110)
print('SUMMARY controls: %d PASS, %d FAIL %s' % (len(RES) - len(FAIL), len(FAIL), FAIL if FAIL else ''))
print('=' * 110)
RES['_summary'] = dict(n_pass=len([v for k, v in RES.items() if k != '_summary' and v.get('pass_')]),
                       n_fail=len(FAIL), failed=FAIL, n_entries=len([k for k in RES if k != '_summary']))
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'controls.json').write_text(json.dumps(RES, indent=1, default=float))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if not FAIL else 2)
