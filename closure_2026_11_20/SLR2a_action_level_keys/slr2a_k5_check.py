#!/usr/bin/env python3
"""SLR2a K5 independent check of the one non-failing screen (F3C on reading J0 at mu_B1b).

A separate code path: CP02's raw coefficients (H_QQ, H_PiPi, H_Pi, H_QPi, c, D, A_infinity, n_eff) in K = 1 units with
mpmath at 60 digits (no log-space shortcuts), on its own radial grid; the W1 ceiling by direct quadrature. Checks one
threshold inside the window (log10 xi = 0) on both footings, raw and blend stiffness, readings J0 and I0.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 slr2a_k5_check.py -> slr2a_k5_check.out / .json
"""
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / 'a0kit'))
import a0kit  # noqa: E402

mp.mp.dps = 60
C_, G_, MPC, MSUN = a0kit.C, a0kit.G, a0kit.MPC, a0kit.MSUN
KPC, PC = MPC / 1e3, MPC / 1e6
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))
FORM = json.load(open(REPO / 'action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json'))
qs = sp.symbols('q')
PIECES = [(sp.Rational(lo), sp.Rational(hi), sp.sympify(e)) for lo, hi, e in FORM['pieces']]
LSTAR = {'canonical': 21.7, 'alt': 22.9}
MU_KIDS = {'canonical': 1.00, 'alt': 0.765}
LINES = []


def out(s):
    LINES.append(s)
    print(s)


_PP = []
_acc = sp.Integer(0)
for _lo, _hi, _e in PIECES:
    _prim = sp.integrate(_e, (qs, _lo, qs)) + _acc
    _PP.append((float(_lo), float(_hi), sp.lambdify(qs, _e, 'mpmath'), sp.lambdify(qs, _prim, 'mpmath')))
    _acc = _prim.subs(qs, _hi)


def fpp_blend(q):
    if q >= 1:
        return mp.mpf(1)
    for lo, hi, e, _ in _PP:
        if lo <= q <= hi:
            return e(mp.mpf(q))
    return mp.mpf(0)


def fp_blend(q):
    if q >= 1:
        return mp.mpf(q)
    for lo, hi, _, pr in _PP:
        if lo <= q <= hi:
            return pr(mp.mpf(q))
    return mp.mpf(0)


def S(u):
    return mp.e ** (-u ** 3)


def Sp(u):
    return -3 * u ** 2 * mp.e ** (-u ** 3)


def Spp(u):
    return (9 * u ** 4 - 6 * u) * mp.e ** (-u ** 3)


def point(mu, eps, u, Pic, gam_fpp, gam_fp_Pi):
    """CP02 coefficients, K = 1 units (lengths Mpc). Returns (healthy, D, A_inf, n_eff)."""
    Cc = mu ** 2 / 2
    q = 1 + eps
    Pi = u * Pic
    H_Q = 2 * Cc * eps * S(u)
    H_QQ = 2 * Cc * S(u)
    H_Pi = Cc * eps ** 2 * Sp(u) / Pic
    H_PiPi = Cc * eps ** 2 * Spp(u) / Pic ** 2
    H_QPi = 2 * Cc * eps * Sp(u) / Pic
    D = H_PiPi - gam_fpp
    c = 1 + gam_fp_Pi - H_Pi + q * H_QPi
    n = q * H_Q + Pi * (1 + gam_fp_Pi - H_Pi)
    if D <= 0:
        return True, D, None, n
    A = q ** 2 * H_QQ - c ** 2 / D
    return bool(A > 0 and n > 0), D, A, n


res = {'header': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.', 'cases': []}
for f, a0 in a0kit.footings().items():
    st = KD1['footings'][f]['setting']
    I0 = mp.mpf(st['I0_Mpc-2'])
    mu = mp.mpf(KD1['footings'][f]['B1']['mu_B1b'])
    h = st['h']
    Od = st['omega_d'] / h ** 2
    OL = 1 - (st['omega_b'] + st['omega_d']) / h ** 2 - KD1['footings'][f]['B1']['Omega_r']
    Lst = mp.mpf(LSTAR[f]) * PC / MPC
    gam = Lst ** 2 / 2
    for lxi in (0.0,):
        xi = mp.mpf(10) ** lxi
        Pic = xi * I0 / 2
        for stiff in ('raw', 'blend'):
            for reading in ('J0', 'I0'):
                bad = []
                for Mb in (1e9, 1e10, 1e11, 1e12):
                    M = Mb * MSUN
                    rM = (G_ * M / a0) ** 0.5
                    rc = 60 * rM
                    r = np.geomspace(KPC, rc, 800)
                    x = r / rM
                    rho = M * x / (np.sqrt(0.25 + x ** 2) * 4 * np.pi * rM ** 3 * x ** 2)
                    gN = G_ * M / r ** 2
                    g = 0.5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a0))
                    # potential by cumulative trapezoid from rc inward (own grid)
                    Ig = np.concatenate([np.cumsum((0.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1], [0.0]])
                    Mtot = M * (np.sqrt(3600.25) + 0.5)
                    dP = Ig if reading == 'J0' else Ig + G_ * Mtot / rc
                    Krho = 4 * np.pi * G_ * rho / C_ ** 2 * MPC ** 2          # Mpc^-2, = K rho_halo (K = 1 units)
                    pts = [(Krho[i] / float(Pic), dP[i] / C_ ** 2) for i in range(len(r))]
                    u_rc = Krho[-1] / float(Pic)
                    pts += [(u_rc * t, dP[-1] / C_ ** 2) for t in np.geomspace(1, 1e-12, 200)]
                    for uu, dphi in pts:
                        uu = mp.mpf(uu)
                        eps = I0 / (2 * mu ** 2) + mp.mpf(dphi)
                        if stiff == 'raw':
                            gf, gfp = gam, gam * uu * Pic
                        else:
                            qb = uu * xi * mp.mpf(Od / OL)
                            gf = gam * fpp_blend(float(qb))
                            gfp = gam * uu * Pic * (fp_blend(float(qb)) / qb if qb > 0 else 0)
                        ok, D, A, n = point(mu, eps, uu, Pic, gf, gfp)
                        if not ok:
                            bad.append((Mb, float(uu), float(D), None if A is None else float(A)))
                rec = dict(footing=f, log10_xi=lxi, stiffness=stiff, reading=reading, n_bad=len(bad),
                           first_bad=bad[:3])
                res['cases'].append(rec)
                out(f'{f:9s} log10 xi {lxi:+.1f} {stiff:5s} {reading}: unhealthy points {len(bad)}'
                    + (f'; e.g. {bad[0]}' if bad else ''))
    # W1 KiDS ceiling at log10 xi = 0 on reading J0, direct quadrature (own grid)
    xi = 1.0
    for Mb in (1e10, 1e11, 1e12):
        M = Mb * MSUN
        rM = (G_ * M / a0) ** 0.5
        rc = 60 * rM
        rout = min(MPC, rc)
        r = np.geomspace(KPC, rc, 6000)
        x = r / rM
        rho = M * x / (np.sqrt(0.25 + x ** 2) * 4 * np.pi * rM ** 3 * x ** 2)
        gN = G_ * M / r ** 2
        g = 0.5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a0))
        Ig = np.concatenate([np.cumsum((0.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1], [0.0]])
        u = (4 * np.pi * G_ * rho / C_ ** 2 * MPC ** 2) / (xi * float(I0) / 2)
        Sv = np.exp(-u ** 3)
        w = Ig * r ** 2
        sel = r <= rout
        cw = np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(r))
        cs = np.cumsum(0.5 * (Sv[1:] * w[1:] + Sv[:-1] * w[:-1]) * np.diff(r))
        ratio = (MU_KIDS[f] / float(mu)) ** 2
        worst = float(np.max(cs[sel[1:]] / (ratio * cw[sel[1:]])))
        res['cases'].append(dict(footing=f, W1_KiDS_Mb=Mb, worst_gated_over_allowed=worst, ok=worst <= 1))
        out(f'{f:9s} W1 KiDS at log10 xi 0, M_b {Mb:.0e}: worst gated / allowed = {worst:.3e} (line 1)')
(HERE / 'slr2a_k5_check.json').write_text(json.dumps(res, indent=1, default=str))
(HERE / 'slr2a_k5_check.out').write_text('\n'.join(LINES) + '\n')
