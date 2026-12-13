#!/usr/bin/env python3
"""QW5_MEMBER_VS_LENS shared machinery.

The frozen member of QW5_INNER_MATCH (commit 0ee9ada7cc) re-solved by the same frozen construction, its
effective gravitating density (T = 1+Q, THEORY.md), the record's exact line-of-sight projection and ESD
(SRH1R's `project`/`dsig_exact` route, re-implemented and cross-checked against the record's own module in
check A3), the same-Lambda background of QW4_LENSING_HALF, and the read-only SLACS / X-COP / MMR1 readers.

No fitted parameter anywhere: the member's charge is the record's committed charge, the carrier is the
F[C,Q] stationary split, the geometry is the record's declared geometry.  Record inputs are read-only;
no network; repo-relative paths only in anything printed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]

# ------------------------------------------------------------------ record inputs (read-only)
RGK1 = REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule'
rgk = runpy.run_path(str(RGK1 / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGK1 / 'rgk1_layout.npz'))
RESULTS = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
STORED = json.loads((LANE.parent / 'QW5_INNER_MATCH' / 'QW5_INNER_MATCH_results.json').read_text())
MMR = json.loads((REPO / 'closure_2026_12_11' / 'MMR1_missing_mass_ratio' / 'mmr1_main.json').read_text())

# ------------------------------------------------------------------ the record's constants (SRH1R)
G_SI = 6.674e-11
C_LIGHT = 299792458.0
MSUN = 1.989e30
KPC = 3.0857e19
MPC = 3.0857e22
GPC = 1e3 * MPC
H_HUBBLE = 0.6736
OMB_H2, OMC_H2 = 0.02237, 0.1200
OM = (OMB_H2 + OMC_H2) / H_HUBBLE ** 2
OL = 1.0 - OM
K_GRAV = 4.0 * math.pi * G_SI
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FOOTINGS = ('canonical', 'alt')
VARIANTS = ('c', 'm', 'p')
KEYS = [f'{v}|{f}' for f in FOOTINGS for v in VARIANTS]
MPC_REC = MPC
MU_BENCH = 198.0 / MPC
LOG10_MB, Z = 10.75, 0.3
UIN_FRAC, UM_FRAC, X_DON = 0.12, 0.20, 3.5
SHELL_EDGES = np.array(COMP['shell_edges'], float)
DONOR_EDGES = COMP['donor_edges']
CUTS = np.array(COMP['log10_Mb_edges'])
W_ROW = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(CUTS, LOG10_MB)) - 1], float) / 10.0


# ------------------------------------------------------------------ the record's Lambda
def Lambda_of(a0):
    """Lambda_t = 16 pi a0^2/c^2 [1/s^2] (QW4_LENSING_HALF H8)."""
    return 16.0 * math.pi * a0 ** 2 / C_LIGHT ** 2


def Lam_nd(a0):
    """Lambda in 1/m^2 (the record's c=1 normalization: Lambda_nd = Lambda_t/c^2)."""
    return Lambda_of(a0) / C_LIGHT ** 2


def rho_Lambda(a0):
    return Lambda_of(a0) / K_GRAV


# ------------------------------------------------------------------ the record's flat background
def _E(z):
    return math.sqrt(OM * (1.0 + z) ** 3 + OL)


def chi(z, n=4000):
    """Comoving distance [m], flat, Omega_L = 1 - Omega_m (SRH1R's h, Omega_b, Omega_c)."""
    H0 = 100.0 * H_HUBBLE * 1e3 / MPC
    zz = np.linspace(0.0, z, n + 1)
    f = 1.0 / np.sqrt(OM * (1.0 + zz) ** 3 + OL)
    return (C_LIGHT / H0) * float(np.trapz(f, zz))


def geometry(zl=0.3, zs=1.0):
    Dl, Ds = chi(zl), chi(zs)
    Dls = Ds - Dl
    return dict(zl=zl, zs=zs, Dl=Dl, Ds=Ds, Dls=Dls, Deff=Dl * Dls / Ds, L=Ds)


GEOM = geometry()
DEFF = GEOM['Deff']
LPATH = GEOM['L']


def kappa_bg(a0):
    """The same-Lambda background's convergence, potential route (QW4_LENSING_HALF, H4):
    kappa_bg = -D_eff Lambda_nd L/6 (all lengths in metres)."""
    return -DEFF * Lam_nd(a0) * LPATH / 6.0


def kappa_bg_mass(a0):
    """The mass-route value 4 pi G D_eff rho_Lambda L/c^2, printed as the route diagnostic."""
    return 4.0 * math.pi * G_SI * DEFF * rho_Lambda(a0) * LPATH / C_LIGHT ** 2


def r_M(Mb_sun, footing):
    """r_M = sqrt(G M_b/a0) [m]."""
    return math.sqrt(G_SI * Mb_sun * MSUN / A0[footing])


# ------------------------------------------------------------------ the frozen member construction
def vfrac(u, a, b):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u > a) & (u < b)
    out[m] = (u[m] ** 3 - a ** 3) / (b ** 3 - a ** 3)
    out[u >= b] = 1.0
    return out


def node(variant='c', footing='canonical', log10Mb=LOG10_MB, z=Z):
    i = int(np.argmin(abs(NODES['LMG'] - log10Mb)))
    j = int(np.argmin(abs(NODES['ZG'] - z)))
    p = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    st = RESULTS['rows'][f'{variant}|{footing}']['static']
    return p, st, float(NODES['LMG'][i]), float(NODES['ZG'][j])


def charge_factory(p, x_ta, w_row=W_ROW):
    """The record's fitted charge Q_rec(u) = M3 + compensated shells - matched debit (units of M_b)."""
    X = float(p['X'])
    total = float(w_row.sum()) * X
    shells = [(float(w) * X, a * x_ta, b * x_ta) for w, a, b in zip(w_row, SHELL_EDGES[:-1], SHELL_EDGES[1:])]

    def Q(u):
        u = np.asarray(u, float)
        q = rgk['M3'](p, u)
        for W, a, b in shells:
            q = q + W * vfrac(u, a, b)
        q = q - total * vfrac(u, DONOR_EDGES[0] * x_ta, DONOR_EDGES[1] * x_ta)
        return q

    def Qu(u):
        """dQ/du, analytic on every piece (M3's law branch derivate u/sqrt(1/4+u^2); its layout branch
        t X/(xs mt)/(1+u/xs)^2; shells and debit 3u^2/(b^3-a^3))."""
        u = np.asarray(u, float)
        X = float(p['X'])
        xs, xset, xta, mt, t = (float(p[k]) for k in ('xs', 'xset', 'xta', 'mt', 't'))
        law_d = u / np.sqrt(0.25 + u * u)
        y = u / xs
        cr_d = X / (xs * mt) * (y / (1.0 + y) ** 2)
        d = np.where(u <= xset, law_d, np.where(u <= xta, t * cr_d, 0.0))
        for W, a, b in shells:
            m = (u > a) & (u < b)
            d = d + np.where(m, W * 3.0 * u * u / (b ** 3 - a ** 3), 0.0)
        b = float(DONOR_EDGES[1]) * x_ta
        a = float(DONOR_EDGES[0]) * x_ta
        m = (u > a) & (u < b)
        d = d - np.where(m, total * 3.0 * u * u / (b ** 3 - a ** 3), 0.0)
        return d

    return Q, Qu, shells, total


def solve_annulus(Q, x, eta, n0=1500, y0=(1e-3, 1e-4), tol=1e-10):
    u1 = UIN_FRAC * x
    U = X_DON * x
    feats = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 3.5]) * x
    feats = feats[(feats > u1) & (feats < U)]
    mesh = np.unique(np.concatenate([np.linspace(u1, U, n0), feats]))

    def ode(t, y):
        C, Cp = y
        pp = (Q(t) - C) / t ** 2
        a = np.abs(pp)
        den = np.where(a >= 1.0, np.nan, 1.0 - a)
        return np.vstack([Cp, 2.0 * Cp / t - eta * eta * (Q(t) - C) / den])

    def bc(ya, yb):
        return np.array([ya[0], yb[0]])

    yy = np.zeros((2, mesh.size))
    yy[0] = y0[0]
    yy[1] = y0[1]
    return solve_bvp(ode, bc, mesh, yy, tol=tol, max_nodes=400000)


def build_poly(um, Cm, Cpm, Cppm, a4, t):
    """Degree-7 carrier in s = u/um with C(0)=C'(0)=C''(0)=C''''(0)=0, a4 fixed, C(1),C'(1),C''(1)
    prescribed (the frozen construction of QW5_INNER_MATCH)."""
    D = 7
    A = np.zeros((7, D + 1))
    b = np.zeros(7)
    for k in range(D + 1):
        A[0, k] = 1.0 if k == 0 else 0.0
        A[1, k] = 1.0 if k == 1 else 0.0
        A[2, k] = 2.0 if k == 2 else 0.0
        A[3, k] = 1.0 if k == 4 else 0.0
        A[4, k] = 1.0
        A[5, k] = k
        A[6, k] = k * (k - 1) if k >= 2 else 0.0
    b[:] = [0.0, 0.0, 0.0, a4, Cm, Cpm * um, Cppm * um ** 2]
    return np.linalg.solve(A[:, :7], b - A[:, 7] * t).tolist() + [t]


def Q_of_C(u, coef, um, eta):
    """The carrier-first inverse Q = C + u^2 B/(u^2+|B|), with Q_u analytic (see the docstring of
    qw5mvl_derive.py for the identity); returns Q, Q_u, C, C_u, p."""
    u = np.asarray(u, float)
    ss = u / um
    C = sum(c * ss ** k for k, c in enumerate(coef))
    Cu = sum(k * c * ss ** (k - 1) for k, c in enumerate(coef) if k >= 1) / um
    Cuu = sum(k * (k - 1) * c * ss ** (k - 2) for k, c in enumerate(coef) if k >= 2) / um ** 2
    B = (2.0 * Cu / u - Cuu) / eta ** 2
    Bu = ((2.0 * Cuu / u - 2.0 * Cu / u ** 2) - _d3C(u, coef, um)) / eta ** 2
    sB = np.sign(B)
    Dm = u * u + np.abs(B)
    p = B / Dm
    Q = C + u * u * p
    Qu = Cu + 2.0 * u * B / Dm + u * u * (Bu * u * u - 2.0 * u * B) / Dm ** 2
    return Q, Qu, C, Cu, p


def _d3C(u, coef, um):
    u = np.asarray(u, float)
    ss = u / um
    return sum(k * (k - 1) * (k - 2) * c * ss ** (k - 3) for k, c in enumerate(coef) if k >= 3) / um ** 3


def build_member(variant='c', footing='canonical', log10Mb=LOG10_MB, z=Z, w_row=W_ROW, q2_target=0.0):
    """Re-solve the frozen construction; return a dict with the piecewise profile functions and metadata."""
    p, st, lmg_grid, zg_grid = node(variant, footing, log10Mb, z)
    x = float(p['xta'])
    eta = MU_BENCH * float(p['rM'])
    Q_rec, Qu_rec, shells, total = charge_factory(p, x, w_row)
    sol = solve_annulus(Q_rec, x, eta)
    u1, um = UIN_FRAC * x, UM_FRAC * x
    Qm = float(Q_rec(np.array([um]))[0])
    Cm = float(sol.sol(um)[0])
    Cpm = float(sol.sol(um)[1])
    pm = (Qm - Cm) / um ** 2
    Bm = um ** 2 * pm / (1.0 - abs(pm))
    Cppm = 2.0 * Cpm / um - eta ** 2 * Bm
    Qr012 = float(Q_rec(np.array([u1]))[0])
    c4t = -eta ** 2 * q2_target / (4.0 * (1.0 - abs(q2_target)))
    a4 = c4t * um ** 4

    def g(t):
        coef = build_poly(um, Cm, Cpm, Cppm, a4, t)
        return float(Q_of_C(np.array([u1]), coef, um, eta)[0][0]) - Qr012

    ts = np.linspace(-1e7, 1e7, 20001)
    gs = np.array([g(t) for t in ts])
    idx = np.where(np.sign(gs[:-1]) != np.sign(gs[1:]))[0]
    roots = []
    for i in idx:
        try:
            roots.append(float(brentq(g, ts[i], ts[i + 1], xtol=1e-15, rtol=1e-15, maxiter=600)))
        except Exception:
            pass
    roots = sorted(roots, key=abs)
    if not roots:
        raise RuntimeError(f'no construction root for {variant}|{footing} at log10Mb={log10Mb}')
    coef = build_poly(um, Cm, Cpm, Cppm, a4, roots[0])
    cu = [float(c) / um ** k for k, c in enumerate(coef)]
    rM = float(p['rM'])
    umax = X_DON * x

    def Q_m(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = Q_of_C(u[m], coef, um, eta)[0]
        if np.any(~m):
            out[~m] = Q_rec(u[~m])
        return out

    def Qu_m(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = Q_of_C(u[m], coef, um, eta)[1]
        if np.any(~m):
            out[~m] = Qu_rec(u[~m])
        return out

    def C_m(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = Q_of_C(u[m], coef, um, eta)[2]
        if np.any(~m):
            out[~m] = sol.sol(u[~m])[0]
        return out

    def Cu_m(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = Q_of_C(u[m], coef, um, eta)[3]
        if np.any(~m):
            out[~m] = sol.sol(u[~m])[1]
        return out

    knots = np.unique(np.concatenate([[1e-5, um, float(p['xset'])],
                                      SHELL_EDGES * x, np.array(DONOR_EDGES) * x, [x, umax]]))
    knots = knots[(knots > 0) & (knots <= umax)]
    return dict(p=p, st=st, variant=variant, footing=footing, log10Mb=log10Mb, z=z, grid_lmg=lmg_grid,
                grid_z=zg_grid, x_ta=x, eta=eta, rM=rM, u1=u1, um=um, umax=umax, coef=coef, c=cu,
                root=roots[0], nroots=len(roots), sol=sol, Q_rec=Q_rec, Qu_rec=Qu_rec, shells=shells,
                total=total, knots=knots, Q=Q_m, Qu=Qu_m, C=C_m, Cu=Cu_m, a0=A0[footing],
                Mb=10.0 ** log10Mb, w_row=np.asarray(w_row, float),
                resid=float(np.max(np.abs(sol.rms_residuals))),
                Q_um=float(Q_m(np.array([um]))[0]), C_um=float(C_m(np.array([um]))[0]))


def QofC_c(u, c, eta):
    """The carrier-first inverse in u-units (c = the committed coefficients c_k of C = sum c_k u^k):
    Q = C + u^2 B/(u^2+|B|), B = (2 C_u/u - C_uu)/eta^2, with Q_u analytic."""
    u = np.asarray(u, float)
    C = sum(ck * u ** k for k, ck in enumerate(c))
    Cu = sum(k * ck * u ** (k - 1) for k, ck in enumerate(c) if k >= 1)
    Cuu = sum(k * (k - 1) * ck * u ** (k - 2) for k, ck in enumerate(c) if k >= 2)
    C3 = sum(k * (k - 1) * (k - 2) * ck * u ** (k - 3) for k, ck in enumerate(c) if k >= 3)
    B = (2.0 * Cu / u - Cuu) / eta ** 2
    Bu = ((2.0 * Cuu / u - 2.0 * Cu / u ** 2) - C3) / eta ** 2
    Dm = u * u + np.abs(B)
    p = B / Dm
    Q = C + u * u * p
    Qu = Cu + 2.0 * u * B / Dm + u * u * (Bu * u * u - 2.0 * u * B) / Dm ** 2
    return Q, Qu, C, Cu, p


def member_stored(variant='c', footing='canonical'):
    """The COMMITTED member of QW5_INNER_MATCH (commit 0ee9ada7cc): the stored inner coefficients c_k
    (u-units) plus the record's charge Q_rec on the annulus.  This is the object the lane takes to data;
    build_member() above is the independent re-solve used as the A0 reproducibility control."""
    key = f'{variant}|{footing}'
    S = STORED['cells'][key]
    p, st, lmg, zg = node(variant, footing)
    x = float(S['x_ta'])
    eta = float(S['eta'])
    rM = float(S['rM'])
    um = UM_FRAC * x
    umax = X_DON * x
    c = [float(v) for v in S['c']]
    Q_rec, Qu_rec, shells, total = charge_factory(p, x)

    def Qm(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = QofC_c(u[m], c, eta)[0]
        if np.any(~m):
            out[~m] = Q_rec(u[~m])
        return out

    def Qum(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = QofC_c(u[m], c, eta)[1]
        if np.any(~m):
            out[~m] = Qu_rec(u[~m])
        return out

    def Cm(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = QofC_c(u[m], c, eta)[2]
        if np.any(~m):
            out[~m] = 0.0   # the carrier on the annulus is not part of the lensing mass; filled by the re-solve
        return out

    def Cum(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u < um
        if np.any(m):
            out[m] = QofC_c(u[m], c, eta)[3]
        if np.any(~m):
            out[~m] = 0.0
        return out

    knots = np.unique(np.concatenate([[1e-5, um, float(p['xset'])], SHELL_EDGES * x,
                                      np.array(DONOR_EDGES) * x, [x, umax]]))
    knots = knots[(knots > 0) & (knots <= umax)]
    return dict(p=p, st=st, variant=variant, footing=footing, log10Mb=LOG10_MB, z=Z, x_ta=x, eta=eta, rM=rM,
                u1=UIN_FRAC * x, um=um, umax=umax, c=c, root=float(S.get('root', float('nan'))),
                Q_rec=Q_rec, Qu_rec=Qu_rec, shells=shells, total=total, knots=knots, Q=Qm, Qu=Qum,
                C=Cm, Cu=Cum, a0=A0[footing], Mb=10.0 ** LOG10_MB, Q_um=float(Qm(np.array([um]))[0]),
                source='stored')


def law_profile(footing, log10Mb=LOG10_MB):
    """The record's own inner charge branch Q = Mph(u) = sqrt(1/4+u^2) - 1/2, capped at X (the record's
    cap), with the carrier absent (only for the record-side comparison and A3)."""
    p, st, _, _ = node('c', footing, log10Mb)
    X = float(p['X'])
    rt = math.sqrt(X * (X + 1.0))

    def Q(u):
        u = np.asarray(u, float)
        return np.minimum(np.sqrt(0.25 + u * u) - 0.5, X)

    def Qu(u):
        u = np.asarray(u, float)
        return np.where(u <= rt, u / np.sqrt(0.25 + u * u), 0.0)

    return dict(Q=Q, Qu=Qu, umax=rt, C=lambda u: np.zeros_like(np.asarray(u, float)),
                Cu=lambda u: np.zeros_like(np.asarray(u, float)), x_ta=rt, knots=np.array([1e-5, rt]), rM=float(p['rM']))


def as_profile(Qfun, Qufun, umax, knots):
    """Bundle a charge profile into the dict the projection functions expect."""
    return dict(Q=Qfun, Qu=Qufun, umax=float(umax), knots=np.asarray(knots, float),
                C=lambda u: np.zeros_like(np.asarray(u, float)), Cu=lambda u: np.zeros_like(np.asarray(u, float)))


# ------------------------------------------------------------------ projection (the record's estimator)
def _gl(n):
    return np.polynomial.legendre.leggauss(n)


def sigma_dim(prof, uR, ngl=128, umax=None):
    """Dimensionless projected density sigma(u_R) = 2 Int_{u_R}^{umax} q(u) u du/sqrt(u^2-u_R^2),
    q = Q_u/(4 pi u^2); Sigma_dark = (M_b/r_M^2) sigma.  Gauss-Legendre in t (u = u_R cosh t),
    split at the profile knots."""
    uR = float(uR)
    U = float(prof['umax'] if umax is None else umax)
    if uR >= U:
        return 0.0
    T = math.acosh(U / uR)
    cuts = [0.0, T]
    for k in np.asarray(prof['knots'], float):
        if uR < k < U:
            cuts.append(math.acosh(k / uR))
    cuts = np.unique(np.array(sorted(cuts)))
    x, w = _gl(ngl)
    tot = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b <= a:
            continue
        hw = 0.5 * (b - a)
        t = 0.5 * (a + b) + hw * x
        u = uR * np.cosh(t)
        q = prof['Qu'](u) / (4.0 * math.pi * u * u)
        tot += float(np.sum(q * np.cosh(t) * w)) * hw
    return 2.0 * uR * tot


def m2d_dim(prof, uR, ngl=128):
    """Dimensionless projected dark mass inside u_R.  Exact spherical identity (no nested integral):

        m2d(<u_R) = 4 pi Int_0^{u_R} u^2 q du + 4 pi Int_{u_R}^{U} u^2 q [1 - sqrt(1-(u_R/u)^2)] du,

    the second term being the part of the outer shells whose projection falls inside u_R.  Both integrands
    are smooth on each profile piece (the second vanishes like (u-u_R)/... at the lower end)."""
    uR = float(uR)
    if uR <= 0:
        return 0.0
    U = float(prof['umax'])
    if uR >= U:
        uR = U * (1.0 - 1e-9)
    q = lambda u: prof['Qu'](u) / (4.0 * math.pi * u * u)
    knots = np.asarray(prof['knots'], float)
    inner = np.unique(np.concatenate([[0.0, min(1e-8, uR * 1e-6)], [uR], knots[(knots > 0) & (knots < uR)]]))
    inner = inner[(inner >= 0) & (inner <= uR)]
    outer = np.unique(np.concatenate([[uR, U],
                                      uR * np.geomspace(1.02, max(1.1, U / uR), 24),
                                      knots[(knots > uR) & (knots < U)]]))
    outer = outer[(outer >= uR) & (outer <= U)]
    x, w = _gl(ngl)
    tot = 0.0
    for a, b in zip(inner[:-1], inner[1:]):
        if b <= a:
            continue
        u = 0.5 * (a + b) + 0.5 * (b - a) * x
        tot += float(np.sum(u * u * q(u) * w)) * 0.5 * (b - a)
    for a, b in zip(outer[:-1], outer[1:]):
        if b <= a:
            continue
        u = 0.5 * (a + b) + 0.5 * (b - a) * x
        frac = 1.0 - np.sqrt(np.maximum(0.0, 1.0 - (uR / u) ** 2))
        tot += float(np.sum(u * u * q(u) * frac * w)) * 0.5 * (b - a)
    return 4.0 * math.pi * tot


def lens_observables(prof, uR, Mb, rM, a0, m2d=None, do_m2d=True):
    """The record's estimator at u_R: Sigma_dark, Sigma_bar, DeltaSigma, kappa_member, kappa_exc, f_DM.
    All in SI + the record's working units (Msun/kpc^2, m/s^2)."""
    sig = sigma_dim(prof, uR)
    scale = Mb * MSUN / rM ** 2                     # kg/m^2 per unit sigma
    Sig = sig * scale
    sbar = (1.0 + (m2d if m2d is not None else m2d_dim(prof, uR))) / (math.pi * uR ** 2) * scale
    DS = sbar - Sig
    kappa = 4.0 * math.pi * G_SI * DEFF * Sig / C_LIGHT ** 2
    kbg = kappa_bg(a0)
    return dict(uR=uR, R_kpc=uR * rM / KPC, Sigma_kg=float(Sig), Sigma_Msun_kpc2=float(Sig / MSUN * KPC ** 2),
                Sigma_bar_Msun_kpc2=float(sbar / MSUN * KPC ** 2),
                DS_Msun_kpc2=float(DS / MSUN * KPC ** 2),
                DS_accel=float(4.0 * G_SI * DS), kappa_member=float(kappa), kappa_bg=float(kbg),
                kappa_lens_tot=float(kappa + kbg),
                kappa_exc=float(kappa),
                f_DM=float((m2d if m2d is not None else m2d_dim(prof, uR))
                          / (1.0 + (m2d if m2d is not None else m2d_dim(prof, uR)))),
                m2d=float(m2d if m2d is not None else m2d_dim(prof, uR)))


# ------------------------------------------------------------------ record-side readers
SLACS_REL = 'real_research/data/slacs_auger2009_lenses.tsv'
SLACS_SHA = 'd78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d'


def slacs_lenses():
    """The committed Auger+2009 SLACS table, read exactly as SLX1 reads it (Auger's cosmology)."""
    import hashlib
    path = REPO / SLACS_REL
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    lines = [l.rstrip('\n') for l in path.read_text(encoding='latin-1').splitlines()]
    hi = [i for i, l in enumerate(lines) if l.startswith('recno')][0]
    hdr = lines[hi].split('\t')
    col = {k: i for i, k in enumerate(hdr)}
    raw = [l.split('\t') for l in lines[hi + 3:] if l.strip() and not l.startswith('#')]

    def F(v):
        try:
            return float(v.strip())
        except Exception:
            return float('nan')

    L = [dict(name=r[col['SDSS']].strip(), zl=F(r[col['zlens']]), zs=F(r[col['zsrc']]), RE=F(r[col['RE']]),
              lME=F(r[col['Mass']]), Fc=F(r[col['Fc']]), eFc=F(r[col['e_Fc']]), Fs=F(r[col['Fs']]),
              eFs=F(r[col['e_Fs']]), lMc=F(r[col['logMc']]), lMs=F(r[col['logMs']]),
              ReV=F(r[col['Re(V)']]), ReI=F(r[col['Re(I)']])) for r in raw]
    OM_A, OL_A, hA = 0.3, 0.7, 0.7
    H0A = 100.0 * hA * 1e3 / MPC
    zg = np.linspace(0, 4, 4001)
    Ez = 1.0 / np.sqrt(OM_A * (1 + zg) ** 3 + OL_A)
    Ig = np.concatenate([[0.0], np.cumsum(0.5 * (Ez[1:] + Ez[:-1]) * np.diff(zg))])
    DC = lambda z: C_LIGHT / H0A * float(np.interp(z, zg, Ig))
    DA = lambda z: DC(z) / (1 + z)
    DA12 = lambda z1, z2: (DC(z2) - DC(z1)) / (1 + z2)
    ARC = 1.0 / 206264.806
    S = [d for d in L if all(np.isfinite([d['zl'], d['zs'], d['RE'], d['lME'], d['Fc'], d['Fs'], d['lMc'],
                                          d['lMs']])) and (np.isfinite(d['ReV']) or np.isfinite(d['ReI']))]
    for d in S:
        for b, o in (('V', 'I'), ('I', 'V')):
            a = d['Re' + b] if np.isfinite(d['Re' + b]) else d['Re' + o]
            d['Re_' + b] = a * ARC * DA(d['zl']) / KPC
            d['DA_l'] = DA(d['zl'])
            d['DA_s'] = DA(d['zs'])
            d['DA_ls'] = DA12(d['zl'], d['zs'])
    return S, sha


def slacs_sigma_crit(d):
    """Sigma_crit [kg/m^2] in Auger's cosmology (SLX1's K0a)."""
    return C_LIGHT ** 2 * d['DA_s'] / (4.0 * math.pi * G_SI * d['DA_l'] * d['DA_ls'])


def xcop_rows(footing='canonical'):
    """MMR1's committed X-COP points: r (R500), Mb_tot, R = M_obs/M_B, yN = g_N/a0."""
    return [p for p in MMR['points'][footing] if p['set'] == 'X-COP']


def Mph(u):
    return np.sqrt(0.25 + np.asarray(u, float) ** 2) - 0.5


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
