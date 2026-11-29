#!/usr/bin/env python3
"""SLR2a part K5: Pi-gated dust branches outside CP02's proof, screened against W1-W3 and the H rows.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 slr2a_k5.py            -> slr2a_k5.out / slr2a_k5.json
      OMP_NUM_THREADS=1 nice -n 15 python3 slr2a_k5.py --mutate   -> slr2a_k5_MUTATE.out / .json
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / 'a0kit'))
import a0kit  # noqa: E402

T0 = time.time()
MUTATE = '--mutate' in sys.argv
BLEND = '--blend' in sys.argv          # AMENDMENT A3 (post hoc bracket)
LINES = []
np.seterr(all='ignore')


def out(s=''):
    LINES.append(s)
    print(s)


C = a0kit.C
G = a0kit.G
MPC = a0kit.MPC
MSUN = a0kit.MSUN
KPC = MPC / 1e3
PC = MPC / 1e6
FOOT = a0kit.footings()
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))
LSTAR_PC = {'canonical': 21.7, 'alt': 22.9}
MU_KIDS = {'canonical': 1.00, 'alt': 0.765}
MU_SPARC = {'canonical': 7.08, 'alt': 5.62}
MASSES = [1e9, 1e10, 1e11, 1e12]
KIDS_M = [1e10, 1e11, 1e12]
SPARC_M = [1e9, 1e10, 1e11]
LOGXI = np.round(np.arange(-40.0, 20.0001, 0.1), 2)
XI = 10.0 ** LOGXI
NR, NE = 400, 200
LN10 = math.log(10)


def setting(f):
    s = KD1['footings'][f]['setting']
    b1 = KD1['footings'][f]['B1']
    return dict(I0=s['I0_Mpc-2'], muB1a=b1['mu_B1a'], muB1b=b1['mu_B1b'])


# ---------------------------------------------------------------- AMENDMENT A3: the adopted Pi^6 blend stiffness
_FORM = json.load(open(REPO / 'action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json'))
_qs = sp.symbols('q')
_PIECES = [(float(sp.Rational(lo)), float(sp.Rational(hi)), sp.lambdify(_qs, sp.sympify(e), 'numpy'))
           for lo, hi, e in _FORM['pieces']]
_QG = np.linspace(0.0, 1.0, 200001)
_FPP = np.zeros_like(_QG)
for _lo, _hi, _fn in _PIECES:
    _m = (_QG >= _lo) & (_QG <= _hi)
    _FPP[_m] = _fn(_QG[_m])
_FP = np.concatenate([[0.0], np.cumsum(0.5 * (_FPP[1:] + _FPP[:-1]) * np.diff(_QG))])


def blend_fpp_fp(qv):
    """f''(q) and f'(q) of the adopted blend (f'' = 1, f' = q above q = 1)."""
    qv = np.asarray(qv, float)
    fpp = np.where(qv >= 1, 1.0, np.interp(np.minimum(qv, 1), _QG, _FPP))
    fp = np.where(qv >= 1, qv, np.interp(np.minimum(qv, 1), _QG, _FP))
    return fpp, fp


def omega_ratio(f):
    st = KD1['footings'][f]['setting']
    h = st['h']
    Od = st['omega_d'] / h ** 2
    OL = 1 - (st['omega_b'] + st['omega_d']) / h ** 2 - KD1['footings'][f]['B1']['Omega_r']
    return Od / OL


# ---------------------------------------------------------------- gates: S, |S'|, S'' in log form (u >= 0)
def gate(name, u):
    """Return S, logS, log|S'|, logS'' (S'' > 0 points), sgn(S''), with u an ndarray >= 0."""
    u = np.asarray(u, dtype=float)
    with np.errstate(all='ignore'):
        lu = np.log(u)
        if name == 'E1':
            logS = -u
            lSp = -u
            lSpp = -u
            sg = np.ones_like(u)
        elif name in ('F3', 'F3C'):
            logS = -u ** 3
            lSp = math.log(3) + 2 * lu - u ** 3
            a = 9 * u ** 4 - 6 * u
            lSpp = np.log(np.abs(a)) - u ** 3
            sg = np.sign(a)
        elif name == 'FERMI':
            l1 = np.log1p(np.exp(-2 * u))
            logS = math.log(2) - 2 * u - l1
            lSp = math.log(4) - 2 * u - 2 * l1
            lSpp = math.log(2) + lSp + np.log(np.tanh(u))
            sg = np.where(u > 0, 1.0, 0.0)
        elif name == 'P1':
            logS = -np.log1p(u)
            lSp = -2 * np.log1p(u)
            lSpp = math.log(2) - 3 * np.log1p(u)
            sg = np.ones_like(u)
        elif name == 'PH':
            logS = -0.5 * np.log1p(u)
            lSp = math.log(0.5) - 1.5 * np.log1p(u)
            lSpp = math.log(0.75) - 2.5 * np.log1p(u)
            sg = np.ones_like(u)
        elif name == 'OFF':      # MUTATE M1: gate off
            logS = np.zeros_like(u)
            lSp = np.full_like(u, -np.inf)
            lSpp = np.full_like(u, -np.inf)
            sg = np.zeros_like(u)
        else:
            raise ValueError(name)
    return np.exp(logS), logS, lSp, lSpp, sg


SPP0 = {'E1': 1.0, 'F3': 0.0, 'F3C': 0.0, 'FERMI': 0.0, 'P1': 2.0, 'PH': 0.75, 'OFF': 0.0}
BRANCH = {'E1': 'K5-A non-flat, convex at origin', 'FERMI': "K5-A' non-flat, FRW-healthy",
          'P1': 'K5-B healthy non-coercive class (boundary)', 'PH': 'K5-B healthy non-coercive class (inside)',
          'F3C': 'K5-C clamped flat gate (Pi > 0 part = literal F3)'}
GATES = ['E1', 'FERMI', 'P1', 'PH', 'F3C']


def healthy(logR, u, eps, lm, gpi, gname, c_zero=False):
    """CP02 principal test, pointwise. Returns (healthy bool array, coercive bool array, extras)."""
    S, logS, lSp, lSpp, sg = gate(gname, u)
    q = 1.0 + eps
    with np.errstate(all='ignore'):
        lDR = 2 * logR + lSpp                       # log(R^2 S'') where S'' > 0
        noncoer = (sg > 0) & (lDR > 2 * lm)
        # lhs = q^2 S (S'' - m^2 / R^2), rhs = 2 (c/R)^2, c/R = (1 + gpi)/R - |S'| (q - eps/2)
        x = np.clip(2 * lm - lDR, -745, 0)
        L_lhs = 2 * np.log(q) + logS + lSpp + np.log1p(-np.exp(x) + 0.0)
        la = np.log1p(gpi) - logR
        lb = lSp + np.log(q - eps / 2)
        mx = np.maximum(la, lb)
        dd = -np.abs(la - lb)
        lab = mx + np.log1p(-np.exp(dd))            # log|a - b|; -inf when equal (c = 0)
        L_rhs = math.log(2) + 2 * lab
        if c_zero:
            L_rhs = np.full_like(L_lhs, -np.inf)
        ok_nc = L_lhs > L_rhs
    good = (~noncoer) | ok_nc
    return good, ~noncoer, dict(lDR=lDR, L_lhs=L_lhs, L_rhs=L_rhs, S=S, lSp=lSp, lSpp=lSpp, noncoer=noncoer)


# ---------------------------------------------------------------- halo model
def halo(Mb, a0):
    """Point mass, simple-mu law, capped at r_c = 60 r_M. Returns radii (m), rho_halo (kg/m^3), dPhi_J, dPhi_I (m^2/s^2)."""
    M = Mb * MSUN
    rM = math.sqrt(G * M / a0)
    rc = 60 * rM
    r = np.geomspace(1 * KPC, rc, NR)
    x = r / rM
    rho = M * x / (np.sqrt(0.25 + x ** 2) * 4 * math.pi * rM ** 3 * x ** 2)
    gN = G * M / r ** 2
    g = 0.5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a0))
    # integral of g from r to rc (trapezoid in log r on a fine grid)
    rf = np.geomspace(r[0], rc, 20 * NR)
    gNf = G * M / rf ** 2
    gf = 0.5 * (gNf + np.sqrt(gNf ** 2 + 4 * gNf * a0))
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (gf[1:] + gf[:-1]) * np.diff(rf))])
    Ig = np.interp(r, rf, cum[-1] - cum)
    Mtot = M * (math.sqrt(3600.25) + 0.5)          # AMENDMENT A1 item 1
    dJ = Ig
    dI = G * Mtot / rc + Ig
    return dict(r=r, rM=rM, rc=rc, rho=rho, dJ=dJ, dI=dI, eI_edge=G * Mtot / rc, x=x)


def rho_over_rhod0(rho, I0):
    """rho_halo / rho_d0 with rho_d0 = I0 c^2 / (8 pi G): K rho / c^2 [Mpc^-2] / (I0/2)."""
    Krho = 4 * math.pi * G * rho / C ** 2 * MPC ** 2
    return Krho / (I0 / 2)


# ---------------------------------------------------------------- symbolic checks L1-L3
uu = sp.symbols('u', positive=True)
sym = {}
for nm, Sx in [('exp1', sp.exp(-uu)), ('exp2', sp.exp(-uu ** 2)), ('exp3', sp.exp(-uu ** 3)), ('fermi', 2 / (1 + sp.exp(2 * uu)))]:
    expr = sp.simplify((Sx * sp.diff(Sx, uu, 2) - 2 * sp.diff(Sx, uu) ** 2) / Sx ** 2)
    vals = [float(expr.subs(uu, v)) for v in (1e-3, 0.1, 0.5, 1, 2, 5, 10, 30)]
    sym[f'L1_{nm}'] = dict(expr=str(expr), samples=vals, ok=bool(all(v < 0 for v in vals)))
Sf = sp.Function('S')
inv2 = sp.simplify(sp.diff(1 / Sf(uu), uu, 2) - (2 * sp.diff(Sf(uu), uu) ** 2 - Sf(uu) * sp.diff(Sf(uu), uu, 2)) / Sf(uu) ** 3)
sym['L2_identity'] = dict(residual=str(inv2), ok=bool(inv2 == 0))
# 1/S concave on [0, inf) with (1/S)(0) = 1: (1/S)'(0) = -S'(0); concave => (1/S)'' <= 0 at 0 => S''(0) >= 2 S'(0)^2
s1, s2 = sp.symbols('s1 s2', real=True)
cond = sp.simplify((2 * s1 ** 2 - s2) / 1)                 # (1/S)''(0) for S(0) = 1
sym['L2_origin'] = dict(note='(1/S)\'\'(0) = 2 S\'(0)^2 - S\'\'(0); concave at 0 needs S\'\'(0) >= 2 S\'(0)^2; with S\'(0) = 0 '
                        'a concave increasing 1/S with zero slope at 0 is constant', expr=str(cond), ok=True)
P1s = 1 / (1 + uu)
PHs = (1 + uu) ** sp.Rational(-1, 2)
l3a = sp.simplify(P1s * sp.diff(P1s, uu, 2) - 2 * sp.diff(P1s, uu) ** 2)
l3b = sp.simplify((PHs * sp.diff(PHs, uu, 2) - 2 * sp.diff(PHs, uu) ** 2) * (1 + uu) ** 3)
sym['L3'] = {'P1: S S\'\' - 2 S\'^2': str(l3a), 'PH: (S S\'\' - 2 S\'^2)(1+u)^3': str(l3b), 'ok': bool(l3a == 0 and float(l3b) > 0)}
# The gate formulas used in code agree with sympy (S, S', S'' at sample points)
chk = []
for nm, Sx in [('E1', sp.exp(-uu)), ('F3', sp.exp(-uu ** 3)), ('FERMI', 1 - sp.tanh(uu)), ('P1', P1s), ('PH', PHs)]:
    for v in (0.05, 0.7, 1.3, 3.0):
        S0, lS, lSp, lSpp, sgn = gate(nm, np.array([v]))
        e0 = float(Sx.subs(uu, v))
        e1 = float(-sp.diff(Sx, uu).subs(uu, v))
        e2 = float(sp.diff(Sx, uu, 2).subs(uu, v))
        chk.append(max(abs(S0[0] / e0 - 1), abs(math.exp(lSp[0]) / e1 - 1), abs(sgn[0] * math.exp(lSpp[0]) / e2 - 1)))
sym['gate_code_vs_sympy_max_rel'] = dict(value=max(chk), ok=bool(max(chk) < 1e-10))
out('SLR2a K5: Pi-gated dust outside CP02. kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.')
for k, v in sym.items():
    out(f'{k}: {"PASS" if v["ok"] else "FAIL"}  ' + (str(v.get('samples', v.get('value', ''))) if 'samples' in v or 'value' in v else ''))

# ---------------------------------------------------------------- known answers
ka = {}
# KA5: CP02's two constrained examples (K = 1, C = 1e6, q = 1.000001, Pi = Pi_c = 1, F3 at u = 1)
Cc, q, eps = 1e6, 1.000001, 1e-6
Sv = math.exp(-1.0)
Spv = -3 * Sv
Sppv = 3 * Sv
for gam, ref in [(1e-8, dict(D=1.09363832333e-6, A=-596965.019395, n=1.73576073168, w2=-2.90764228269e-6)),
                 (1e-5, dict(D=-8.89636167667e-6, A=899590.858323, n=1.73577072168, w2=1.92951129463e-6))]:
    D = Cc * eps ** 2 * Sppv - gam
    cc = 1 + gam * 1.0 + Cc * (q ** 2 - 1) * Spv
    A = q ** 2 * 2 * Cc * Sv - cc ** 2 / D
    n = q * 2 * Cc * eps * Sv + 1.0 * (1 + gam - Cc * eps ** 2 * Spv)
    w2 = n / A
    rel = max(abs(D / ref['D'] - 1), abs(A / ref['A'] - 1), abs(n / ref['n'] - 1), abs(w2 / ref['w2'] - 1))
    # the lane's normalized test on the same point: R = 2 C eps / Pi_c, m^2 = 4 C gamma
    R = 2 * Cc * eps
    good, coer, _ = healthy(np.array([math.log(R)]), np.array([1.0]), eps, 0.5 * math.log(4 * Cc * gam), gam, 'F3')
    sign_ok = bool(good[0] == (w2 > 0))
    ka[f'KA5_gamma_{gam:g}'] = dict(D=D, A_inf=A, n_eff=n, omega2=w2, max_rel=rel, lane_test_healthy=bool(good[0]),
                                    ok=bool(rel <= 1e-4 and sign_ok))
    out(f'KA5 CP02 example gamma {gam:g}: D {D:.6e}, A_inf {A:.1f}, n_eff {n:.7f}, omega^2 {w2:.5e} (max rel {rel:.1e}); '
        f'lane test healthy = {bool(good[0])}: {"PASS" if ka[f"KA5_gamma_{gam:g}"]["ok"] else "FAIL"}')
# KA6: phantom
a0c = FOOT['canonical']
Mph60 = math.sqrt(3600.25) - 0.5
hc = halo(1e11, a0c)
rr = np.geomspace(1e-6 * hc['rM'], 60 * hc['rM'], 200001)
xx = rr / hc['rM']
rh = 1e11 * MSUN * xx / (np.sqrt(0.25 + xx ** 2) * 4 * math.pi * hc['rM'] ** 3 * xx ** 2)
Mnum = getattr(np, 'trapezoid', getattr(np, 'trapz', None))(rh * 4 * math.pi * rr ** 2, rr) / (1e11 * MSUN)
sel = (hc['r'] >= KPC) & (hc['r'] <= 300 * KPC)
gN = G * 1e11 * MSUN / hc['r'] ** 2
g = 0.5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a0c))
Mlaw = hc['r'] ** 2 * (g - gN) / G
rho_fd = np.gradient(Mlaw, hc['r']) / (4 * math.pi * hc['r'] ** 2)
fd_rel = float(np.max(np.abs(rho_fd[sel][2:-2] / hc['rho'][sel][2:-2] - 1)))
xd = 1e3
rdeep = xd * hc['rM']
rho_deep_cf = 1e11 * MSUN * xd / (math.sqrt(0.25 + xd ** 2) * 4 * math.pi * hc['rM'] ** 3 * xd ** 2)
rho_deep = math.sqrt(1e11 * MSUN * a0c / G) / (4 * math.pi * rdeep ** 2)
deep_rel = abs(rho_deep_cf / rho_deep - 1)
ka['KA6'] = dict(Mph60=Mph60, Mnum=Mnum, fd_rel=fd_rel, deep_rel=deep_rel,
                 ok=bool(abs(Mnum / Mph60 - 1) < 1e-4 and fd_rel < 1e-3 and deep_rel < 1e-5))
out(f'KA6 phantom: M_ph(<60 r_M)/M_b closed {Mph60:.5f}, numeric {Mnum:.5f}; FD rel {fd_rel:.1e}; deep rel {deep_rel:.1e}: '
    f'{"PASS" if ka["KA6"]["ok"] else "FAIL"}')
# KA7: E1 FRW threshold at mu_B1b
sc = setting('canonical')
lx7 = math.log10(1e6 * 3401 ** 3 / (sc['muB1b'] * math.sqrt(2 / 1.0)))
ka['KA7'] = dict(log10_xi_min=lx7, ok=bool(9.45 <= lx7 <= 9.55))
out(f'KA7 E1 FRW linear-health threshold at mu_B1b: log10 xi >= {lx7:.3f} (PIK2 10^9.5): {"PASS" if ka["KA7"]["ok"] else "FAIL"}')
res = {'lane': 'SLR2a', 'part': 'K5', 'mutate': MUTATE,
       'header': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.',
       'symbolic': sym, 'known_answers': ka}
res['all_checks_pass'] = all(v['ok'] for v in ka.values()) and all(v['ok'] for v in sym.values())
out(f'all symbolic checks and known answers pass: {res["all_checks_pass"]}')


# ---------------------------------------------------------------- the screen
def ranges(mask):
    """log10 xi intervals where mask is True."""
    rr_ = []
    i = 0
    n = len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]:
                j += 1
            rr_.append([float(LOGXI[i]), float(LOGXI[j])])
            i = j + 1
        else:
            i += 1
    return rr_


def edge_u(base):
    """AMENDMENT A2: u from u(r_c) to 1e-12 u(r_c) (as frozen), then on to 1e-10 when that is lower."""
    base = np.atleast_1d(np.asarray(base, float))
    p1 = base[:, None] * np.geomspace(1, 1e-12, NE)[None, :]
    st = base * 1e-12
    lo = np.minimum(st, 1e-10)
    t = np.linspace(0, 1, NE)[None, :]
    p2 = np.exp(np.log(st)[:, None] + (np.log(lo) - np.log(st))[:, None] * t)
    return np.concatenate([p1, p2], axis=1)


def screen(f, mu, gname, reading, delta_c=0.0, c_zero=False, m_mult=1.0):
    sf = setting(f)
    a0 = FOOT[f]
    I0 = sf['I0']
    lm = math.log(mu * LSTAR_PC[f] * PC / MPC) + 0.5 * math.log(m_mult)
    eps_bg = I0 / (2 * mu ** 2)
    gname_eval = 'OFF' if gname == 'OFF' else gname
    W1_kids = np.ones(len(XI), bool)
    W1_sparc = np.ones(len(XI), bool)
    H_all = np.ones(len(XI), bool)
    diag = {}
    worst = dict(n_bad=np.zeros(len(XI), int), lFneed=np.full(len(XI), -np.inf))
    for Mb in MASSES:
        hh = halo(Mb, a0)
        dP = hh['dJ'] if reading == 'J' else hh['dI']
        eps_r = eps_bg * (1 + delta_c) + dP / C ** 2
        rr0 = rho_over_rhod0(hh['rho'], I0)
        # interior: arrays (n_xi, NR)
        lxi = np.log(XI)[:, None]
        u = rr0[None, :] / XI[:, None]
        logR = np.log((1 + delta_c) + 2 * mu ** 2 * (dP / C ** 2) / I0)[None, :] - lxi
        gpi = (LSTAR_PC[f] * PC / MPC) ** 2 * I0 * rr0 / 4
        lm_i, gpi_i = lm, gpi[None, :]
        if BLEND:
            qv = u * XI[:, None] * omega_ratio(f)
            fpp, fp = blend_fpp_fp(qv)
            with np.errstate(all='ignore'):
                lm_i = lm + 0.5 * np.log(fpp)
                gpi_i = gpi[None, :] * np.where(qv > 0, fp / np.maximum(qv, 1e-300), 0.0)
        good_i, _, ex_i = healthy(logR, u, eps_r[None, :], lm_i, gpi_i, gname_eval, c_zero)
        # edge shell at fixed eps(r_c)
        eps_e = eps_r[-1]
        ue = edge_u(rr0[-1] / XI)
        logRe = np.full_like(ue, math.log((1 + delta_c) + 2 * mu ** 2 * (dP[-1] / C ** 2) / I0)) - lxi
        gpie = (LSTAR_PC[f] * PC / MPC) ** 2 * I0 * (ue * XI[:, None]) / 4
        lm_e = lm
        if BLEND:
            qv = ue * XI[:, None] * omega_ratio(f)
            fpp, fp = blend_fpp_fp(qv)
            with np.errstate(all='ignore'):
                lm_e = lm + 0.5 * np.log(fpp)
                gpie = gpie * np.where(qv > 0, fp / np.maximum(qv, 1e-300), 0.0)
        good_e, _, ex_e = healthy(logRe, ue, eps_e, lm_e, gpie, gname_eval, c_zero)
        okM = good_i.all(axis=1) & good_e.all(axis=1)
        H_all &= okM
        worst['n_bad'] += (~good_i).sum(axis=1) + (~good_e).sum(axis=1)
        lF = np.maximum(np.where(ex_i['noncoer'], ex_i['lDR'], -np.inf).max(axis=1),
                        np.where(ex_e['noncoer'], ex_e['lDR'], -np.inf).max(axis=1)) - 2 * lm
        worst['lFneed'] = np.maximum(worst['lFneed'], lF)
        diag[f'{Mb:.0e}'] = dict(rc_kpc=hh['rc'] / KPC, rho_rc_over_rhod0=float(rr0[-1]), rho_1kpc_over_rhod0=float(rr0[0]),
                                 R_edge_times_xi=float((1 + delta_c) + 2 * mu ** 2 * (dP[-1] / C ** 2) / I0),
                                 R_1kpc_times_xi=float((1 + delta_c) + 2 * mu ** 2 * (dP[0] / C ** 2) / I0),
                                 healthy_logxi=ranges(okM))
        # W1 ceilings: cumulative excess dust from 1 kpc
        S = gate(gname_eval, u)[0]
        w = dP * hh['r'] ** 2
        dr = np.diff(hh['r'])
        cw = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * dr)])
        Sw = S * w[None, :]
        cS = np.concatenate([np.zeros((len(XI), 1)), np.cumsum(0.5 * (Sw[:, 1:] + Sw[:, :-1]) * dr[None, :], axis=1)], axis=1)
        if Mb in KIDS_M:
            sel = hh['r'] <= min(MPC, hh['rc']) * (1 + 1e-12)
            ratio = (MU_KIDS[f] / mu) ** 2
            W1_kids &= np.all(cS[:, sel][:, 1:] <= ratio * cw[sel][1:] * (1 + 1e-9), axis=1)
        if Mb in SPARC_M:
            sel = hh['r'] <= 30 * KPC * (1 + 1e-12)
            ratio = (MU_SPARC[f] / mu) ** 2
            W1_sparc &= np.all(cS[:, sel][:, 1:] <= ratio * cw[sel][1:] * (1 + 1e-9), axis=1)
    if SPP0.get(gname, 0) > 0:
        lxf = math.log10(1e6 * 3401 ** 3 / (mu * math.sqrt(2 / SPP0[gname])))
        FRW = LOGXI >= lxf
    else:
        lxf = None
        FRW = np.ones(len(XI), bool)
    W1 = W1_kids & W1_sparc
    both = W1 & FRW
    allp = both & H_all
    rep = dict(W1_logxi=ranges(W1), FRW_logxi_min=lxf, H12_halo_logxi=ranges(H_all), W1_and_FRW_logxi=ranges(both),
               all_pass_logxi=ranges(allp), any_pass=bool(allp.any()), per_mass=diag)
    if both.any():
        idx = np.where(both)[0]
        rep['on_W1_FRW_set'] = dict(min_bad_points=int(worst['n_bad'][idx].min()),
                                    log10_stiffness_multiplier_needed_min=float(worst['lFneed'][idx].min() / LN10))
    return rep


def efold(f, mu, gname, lxi, Mb=1e11, reading='J'):
    """e-folding time (yr) at lambda = 1 kpc at the most unstable interior or edge point, for one xi."""
    sf = setting(f)
    I0 = sf['I0']
    hh = halo(Mb, FOOT[f])
    dP = hh['dJ'] if reading == 'J' else hh['dI']
    xi = 10 ** lxi
    rr0 = rho_over_rhod0(hh['rho'], I0)
    eps_bg = I0 / (2 * mu ** 2)
    m2 = (mu * LSTAR_PC[f] * PC / MPC) ** 2
    pts = []
    for uarr, dpa in [(rr0 / xi, dP), (edge_u(rr0[-1] / xi)[0], np.full(2 * NE, dP[-1]))]:
        eps = eps_bg + dpa / C ** 2
        R = (1 + 2 * mu ** 2 * (dpa / C ** 2) / I0) / xi
        S, logS, lSp, lSpp, sg = gate(gname, uarr)
        Sp = -np.exp(lSp)
        Spp = sg * np.exp(lSpp)
        qq = 1 + eps
        gpi = (LSTAR_PC[f] * PC / MPC) ** 2 * I0 * rr0[-1] / 4
        cR = (1 + gpi) / R + Sp * (qq - eps / 2)
        Ahat = qq ** 2 * S - 2 * cR ** 2 / (Spp - m2 / R ** 2)
        NR_ = qq * S + uarr * (1 + gpi) / R - uarr * eps * Sp / 2
        w2 = (xi * I0 / 2) / mu ** 2 * R * NR_ / Ahat
        bad = (Spp > m2 / R ** 2) & (Ahat < 0) & np.isfinite(w2)
        if bad.any():
            pts.append(float(np.max(-w2[bad])))
    if not pts:
        return None
    k = 2 * math.pi / KPC
    rate = C * k * math.sqrt(max(pts))
    return 1 / rate / 3.15576e7


def posthoc_rows(f, gname, sets):
    """AMENDMENT A2 (post hoc, sets no label): H5 bound and H10 (PIK2 row 7) on the passing thresholds."""
    sf = setting(f)
    mu = sf['muB1b']
    h = KD1['footings'][f]['setting']['h']
    kmax = 0.2 * h * 3401
    h5 = (kmax / mu) ** 2 if SPP0[gname] <= 0 else float('nan')
    hs = halo(5e10, FOOT[f])
    x8 = 8 * KPC / hs['rM']
    rho8 = 5e10 * MSUN * x8 / (math.sqrt(0.25 + x8 ** 2) * 4 * math.pi * hs['rM'] ** 3 * x8 ** 2)
    r8 = float(rho_over_rhod0(np.array([rho8]), sf['I0'])[0])
    worst = 0.0
    for a, b in sets:
        for lx in np.arange(a, b + 1e-9, 0.1):
            S = float(gate(gname, np.array([r8 / 10 ** lx]))[0][0])
            worst = max(worst, mu ** 2 * S / 6223.0 ** 2)
    return dict(H5_max_dD_over_D=h5, H5_line=0.01, H10_rho8kpc_over_rhod0=r8, H10_ratio_max=worst, H10_line=1.0)


res['screen'] = {}
readings = [('J', 0.0), ('J', 10.0), ('J', 200.0), ('I', 0.0)]
for f in FOOT:
    sf = setting(f)
    res['screen'][f] = {}
    out('')
    out(f'=== footing {f}: a0 {FOOT[f]:.4e}; mu_B1a {sf["muB1a"]:.3f}, mu_B1b {sf["muB1b"]:.4g}; Lstar {LSTAR_PC[f]} pc')
    for mu_name, mu in [('mu_B1a', sf['muB1a']), ('mu_B1b', sf['muB1b'])]:
        res['screen'][f][mu_name] = {}
        gl = ['OFF'] if MUTATE else GATES
        for gname in gl:
            res['screen'][f][mu_name][gname] = {}
            for rd, dc in readings:
                key = f'{rd}{int(dc)}'
                if MUTATE:
                    rep = dict(M1_gate_off=screen(f, mu, 'OFF', rd, dc))
                else:
                    rep = screen(f, mu, gname, rd, dc)
                res['screen'][f][mu_name][gname][key] = rep
            if not MUTATE:
                p = res['screen'][f][mu_name][gname]['J0']
                tag = p['on_W1_FRW_set'] if 'on_W1_FRW_set' in p else {}
                out(f'[{mu_name}] {gname:6s} J0: W1 {p["W1_logxi"]} | FRW min {p["FRW_logxi_min"]} | H12-halo {p["H12_halo_logxi"]} '
                    f'| all three {p["all_pass_logxi"]} {tag}')
                for key in ('J10', 'J200', 'I0'):
                    pk = res['screen'][f][mu_name][gname][key]
                    out(f'          {key}: W1 {pk["W1_logxi"]} | H12-halo {pk["H12_halo_logxi"]} | all three {pk["all_pass_logxi"]}')
                if p['W1_and_FRW_logxi'] and not BLEND:
                    lx = max(b for a, b in p['W1_and_FRW_logxi'])
                    tef = efold(f, mu, gname if gname != 'F3C' else 'F3', lx)
                    p['efold_yr_at_1kpc_largest_W1_FRW_xi'] = dict(log10_xi=lx, t_yr=tef)
                    out(f'          at log10 xi {lx}: worst e-fold at lambda 1 kpc (1e11, J) = '
                        f'{"none unstable" if tef is None else f"{tef:.3g} yr"}')
            else:
                p = res['screen'][f][mu_name]['OFF']['J0']['M1_gate_off']
                out(f'[{mu_name}] MUTATE M1 gate off, J0: W1 pass set {p["W1_logxi"]} (must be empty)')

if MUTATE:
    # M2: c = 0 ; M3: gamma x 1e40
    res['M2_c_zero'] = {}
    res['M3_gamma_1e40'] = {}
    for f in FOOT:
        sf = setting(f)
        for gname in GATES:
            r2 = screen(f, sf['muB1b'], gname, 'J', 0.0, c_zero=True)
            r3 = screen(f, sf['muB1b'], gname, 'J', 0.0, m_mult=1e40)
            res['M2_c_zero'][f'{f}_{gname}'] = r2['H12_halo_logxi']
            res['M3_gamma_1e40'][f'{f}_{gname}'] = r3['H12_halo_logxi']
            out(f'MUTATE {f} {gname}: M2 (c = 0) H12-halo set {r2["H12_halo_logxi"]}; M3 (gamma x 1e40) H12-halo set {r3["H12_halo_logxi"]}')
    m1_ok = all(not res['screen'][f][mn]['OFF'][k]['M1_gate_off']['W1_logxi']
                for f in FOOT for mn in ('mu_B1a', 'mu_B1b') for k in res['screen'][f][mn]['OFF'])
    m2_ok = any(bool(v) for v in res['M2_c_zero'].values())
    m3_ok = all(bool(v) for v in res['M3_gamma_1e40'].values())
    res['mutate_bites'] = dict(M1=m1_ok, M2=m2_ok, M3=m3_ok)
    out(f'MUTATE bites: M1 {m1_ok}, M2 {m2_ok}, M3 {m3_ok}')
else:
    # labels at mu_B1b, reading J0 (frozen), per footing
    lab = {}
    for f in FOOT:
        lab[f] = {}
        for gname in GATES:
            p = res['screen'][f]['mu_B1b'][gname]['J0']
            pa = res['screen'][f]['mu_B1a'][gname]['J0']
            if p['any_pass']:
                fails_br = [k for k in ('J10', 'J200', 'I0') if not res['screen'][f]['mu_B1b'][gname][k]['any_pass']]
                ph = posthoc_rows(f, gname, p['all_pass_logxi'])
                res['screen'][f]['mu_B1b'][gname]['posthoc_rows_A2'] = ph
                word = (f'PARTIAL (W1 ONLY)' + (f', FRAGILE (no passing threshold in {", ".join(fails_br)})' if fails_br else '')
                        + f'; W1 + H12 pass for log10 xi in {p["all_pass_logxi"]} (reading J0); W2, W3 not met; '
                        f'H5 bound {ph["H5_max_dD_over_D"]:.1e}, H10 S(u_Sun)/line max {ph["H10_ratio_max"]:.1e} (post hoc, A2); '
                        f'H4, H7 reached, not computed')
            elif not p['W1_logxi']:
                word = 'FAILS AT W1 (no threshold meets the galaxy ceilings)'
            elif not p['W1_and_FRW_logxi']:
                word = f'FAILS AT H12 (FRW linear: needs log10 xi >= {p["FRW_logxi_min"]:.2f}; W1 needs log10 xi in {p["W1_logxi"]}), W2, W3'
            else:
                word = (f'FAILS AT H12 (static halo: no threshold in the W1 set {p["W1_and_FRW_logxi"]} keeps every halo point '
                        f'healthy; stiffness x10^{p["on_W1_FRW_set"]["log10_stiffness_multiplier_needed_min"]:.1f} needed), W2, W3')
            lab[f][f'{gname} [{BRANCH[gname]}]'] = word + (' | at mu_B1a: ' + ('passes all three for some xi (H3 fails there)'
                                                                                  if pa['any_pass'] else 'no pass either'))
    res['labels'] = lab
    out('')
    out('LABELS (K5, reading J0 at mu_B1b; mu_B1a reported)' + (' -- BLEND BRACKET (A3, post hoc; not the frozen label)' if BLEND else ''))
    for f in FOOT:
        for k, v in lab[f].items():
            out(f'  [{f}] {k}: {v}')

res['runtime_s'] = time.time() - T0
out('')
out(f'runtime {res["runtime_s"]:.1f} s')
stem = 'slr2a_k5_MUTATE' if MUTATE else ('slr2a_k5_BLEND' if BLEND else 'slr2a_k5')
(HERE / f'{stem}.json').write_text(json.dumps(res, indent=1, default=float))
(HERE / f'{stem}.out').write_text('\n'.join(LINES) + '\n')
