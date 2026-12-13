#!/usr/bin/env python3
"""QW5_CARRIER_STATIONARY shared helpers: read-only record inputs, the record's charge, the member.

Nothing here writes to the record.  Read-only:
  astra_63_push/compensated_results.json, astra_63_push/compensated.json,
  closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py,rgk1_layout.npz},
  qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json (the stored member, control only).

The member construction is QW5_INNER_MATCH's frozen algorithm, re-implemented here so this lane's residual
measurements do not depend on that lane's scripts being runnable (they are: the control S1 shows the
reconstruction reproduces the stored member).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import runpy
from pathlib import Path

import numpy as np
import scipy.linalg as sla
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.interpolate import PPoly

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
RGK1 = REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule'
rgk = runpy.run_path(str(RGK1 / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGK1 / 'rgk1_layout.npz'))
RESULTS = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
STORED = json.loads((LANE.parent / 'QW5_INNER_MATCH' / 'QW5_INNER_MATCH_results.json').read_text())

MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC                 # MKV1 conditional constant-stiffness benchmark
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
UIN_FRAC = 0.12
UM_FRAC = 0.20

cuts = np.array(COMP['log10_Mb_edges'])
w_row = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(cuts, LOG10_MB)) - 1], float) / 10.0
shell_edges = np.array(COMP['shell_edges'], float)
donor_edges = COMP['donor_edges']


def vfrac(u, a, b):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u > a) & (u < b)
    out[m] = (u[m] ** 3 - a ** 3) / (b ** 3 - a ** 3)
    out[u >= b] = 1.0
    return out


def cell(variant='c', footing='canonical'):
    i = int(np.argmin(abs(NODES['LMG'] - LOG10_MB)))
    j = int(np.argmin(abs(NODES['ZG'] - Z)))
    p = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    st = RESULTS['rows'][f'{variant}|{footing}']['static']
    return p, st


def charge_factory(p, x_ta):
    """The record's fitted enclosed clock charge Q_rec(u): M3 + the compensated shell table - matched debit."""
    X = float(p['X'])
    total = w_row.sum() * X
    shells = [(w * X, a * x_ta, b * x_ta) for w, a, b in zip(w_row, shell_edges[:-1], shell_edges[1:])]

    def Q(u):
        u = np.asarray(u, float)
        q = rgk['M3'](p, u)
        for W, a, b in shells:
            q = q + W * vfrac(u, a, b)
        q = q - total * vfrac(u, donor_edges[0] * x_ta, donor_edges[1] * x_ta)
        return q
    return Q


def solve_annulus(Q, x, eta, n0=1500, y0=(1e-3, 1e-4), tol=1e-10):
    """QV5_INNER_MATCH's frozen annulus solve: C(u1)=C(3.5x)=0, Q = Q_rec, collocation (4th-order Lobatto IIIA)."""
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
    return solve_bvp(ode, bc, mesh, yy, tol=tol, max_nodes=300000)


def derivs(u, coef, um):
    """C, C_u, C_uu of the member's inner polynomial given coefficients in u (c_0..c_7)."""
    u = np.asarray(u, float)
    C = sum(c * u ** k for k, c in enumerate(coef))
    Cp = sum(k * c * u ** (k - 1) for k, c in enumerate(coef) if k >= 1)
    Cpp = sum(k * (k - 1) * c * u ** (k - 2) for k, c in enumerate(coef) if k >= 2)
    return C, Cp, Cpp


def QofC(u, coef, um, eta):
    """The carrier-first inverse: Q = C + u^2 p, p = B/(u^2+|B|), B = (2C_u/u - C_uu)/eta^2."""
    C, Cp, Cpp = derivs(u, coef, um)
    B = (2.0 * Cp / u - Cpp) / eta ** 2
    pp = B / (u * u + np.abs(B))
    return C + u ** 2 * pp, pp, B, C, Cp


def build_member_poly(um, Cm, Cpm, Cppm, a4, t):
    """QW5_INNER_MATCH's degree-7 carrier; C(0)=C'(0)=C''(0)=0, C''''(0)=a4, C,C',C'' at u_m prescribed."""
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
    nfix = 7
    return np.linalg.solve(A[:, :nfix], b - A[:, nfix] * t).tolist() + [t]


def to_u_basis(coef_s, um):
    """build_member_poly returns coefficients in s = u/um; derivs/QofC work in coefficients of u."""
    return [c / um ** k for k, c in enumerate(coef_s)]


def find_root(um, Cm, Cpm, Cppm, a4, Qr012, eta, half=1e7, n=20001):
    """Frozen root rule: scan a_7, bracket sign changes, Brent-refine, smallest |a_7|."""
    def g(t):
        coef = to_u_basis(build_member_poly(um, Cm, Cpm, Cppm, a4, t), um)
        return float(QofC(np.array([UIN_FRAC * um / UM_FRAC]), coef, um, eta)[0][0]) - Qr012
    ts = np.linspace(-half, half, n)
    gs = np.array([g(t) for t in ts])
    sgn = np.where(np.sign(gs[:-1]) != np.sign(gs[1:]))[0]
    roots = []
    for i in sgn:
        try:
            roots.append(float(brentq(g, ts[i], ts[i + 1], xtol=1e-15, rtol=1e-15, maxiter=600)))
        except Exception:
            pass
    return sorted(roots, key=abs), len(sgn)


class Member:
    """One full member 0 -> 3.5 x_ta: the inner degree-7 carrier and the record's annulus carrier."""

    def __init__(self, key, variant, footing, sol, coef, um, U, x, eta, Q, qbreaks=()):
        self.key = key
        self.variant = variant
        self.footing = footing
        self.sol = sol              # the collocation solution on [0.12x, 3.5x]
        self.coef = coef            # inner polynomial coefficients in u
        self.um = um
        self.U = U
        self.x = x
        self.eta = eta
        self.Q = Q                  # the record's charge factory
        self.qbreaks = tuple(float(v) for v in qbreaks)   # every kink of the record's charge on (0, U)
        self.cp_poly = PPoly(sol.sol.c[:, :, 1], sol.sol.x)   # the collocation derivative, as a spline

    # ---- carrier and charge on the member's own pieces
    def C(self, u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u <= self.um
        if m.any():
            out[m] = derivs(u[m], self.coef, self.um)[0]
        if (~m).any():
            out[~m] = self.sol.sol(u[~m])[0]
        return out

    def Cu(self, u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u <= self.um
        if m.any():
            out[m] = derivs(u[m], self.coef, self.um)[1]
        if (~m).any():
            out[~m] = self.sol.sol(u[~m])[1]
        return out

    def Cuu_member(self, u):
        """d/du of the member's own C_u representation (exact for the polynomial; the collocation spline's
        derivative on the annulus).  This is the derivative the solver itself controls at its nodes."""
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u <= self.um
        if m.any():
            out[m] = derivs(u[m], self.coef, self.um)[2]
        if (~m).any():
            out[~m] = self.cp_poly.derivative()(u[~m])
        return out

    def Qin(self, u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        m = u <= self.um
        if m.any():
            out[m] = QofC(u[m], self.coef, self.um, self.eta)[0]
        if (~m).any():
            out[~m] = self.Q(u[~m])
        return out

    def p(self, u):
        u = np.asarray(u, float)
        return (self.Qin(u) - self.C(u)) / u ** 2

    def R4(self, u, Qin=None):
        """The record's own (N4) residual: C_uu - 2 C_u/u + eta^2 (Q-C)/(1-|p|)."""
        u = np.asarray(u, float)
        C = self.C(u)
        Cu = self.Cu(u)
        Cuu = self.Cuu_member(u)
        QQ = self.Qin(u) if Qin is None else Qin
        pp = (QQ - C) / u ** 2
        return Cuu - 2.0 * Cu / u + self.eta ** 2 * (QQ - C) / (1.0 - np.abs(pp))

    def R5(self, u):
        """The flux form of the same residual: (C_u/(eta^2 u^2))_u + W'(p) = R4/(eta^2 u^2)."""
        u = np.asarray(u, float)
        C = self.C(u)
        Cu = self.Cu(u)
        Cuu = self.Cuu_member(u)
        QQ = self.Qin(u)
        pp = (QQ - C) / u ** 2
        flux_u = Cuu / (self.eta ** 2 * u ** 2) - 2.0 * Cu / (self.eta ** 2 * u ** 3)
        return flux_u + pp / (1.0 - np.abs(pp))

    def Wp(self, u):
        pp = self.p(u)
        return pp / (1.0 - np.abs(pp))

    def Wpp(self, u):
        pp = self.p(u)
        return 1.0 / (1.0 - np.abs(pp)) ** 2

    def nodes_annulus(self):
        return np.asarray(self.sol.x, float)


def build_member(variant, footing, n0=1500, tol=1e-10, y0=(1e-3, 1e-4)):
    """Reconstruct one member exactly by QW5_INNER_MATCH's frozen construction, returning (Member, dict)."""
    p, st = cell(variant, footing)
    x = float(p['xta'])
    eta = MU_BENCH * float(p['rM'])
    Q = charge_factory(p, x)
    u1 = UIN_FRAC * x
    um = UM_FRAC * x
    U = X_DON * x
    sol = solve_annulus(Q, x, eta, n0=n0, y0=y0, tol=tol)
    Qm = float(Q(np.array([um]))[0])
    Cm = float(sol.sol(um)[0])
    Cpm = float(sol.sol(um)[1])
    pm = (Qm - Cm) / um ** 2
    Bm = um ** 2 * pm / (1 - abs(pm))
    Cppm = 2.0 * Cpm / um - eta ** 2 * Bm
    Qr012 = float(Q(np.array([u1]))[0])
    roots, nb = find_root(um, Cm, Cpm, Cppm, 0.0, Qr012, eta)
    if not roots:
        raise RuntimeError('no root for %s|%s' % (variant, footing))
    coef = to_u_basis(build_member_poly(um, Cm, Cpm, Cppm, 0.0, roots[0]), um)
    cu = [coef[k] for k in range(8)]
    X = float(p['X'])
    xset = float(p['xset'])
    xt = float(np.sqrt(X * (X + 1.0)))
    qb = list(shell_edges * x) + [donor_edges[0] * x, donor_edges[1] * x, xset, xt, x]
    qb = sorted(set(v for v in qb if 0.0 < v < U))
    info = dict(variant=variant, footing=footing, x_ta=x, eta=eta, u_m=um, u1=u1, U=U,
                X=X, rM=float(p['rM']),
                root=roots[0], n_roots=len(roots), brackets=nb, c=[float(v) for v in cu],
                Cm=Cm, Cpm=Cpm, Cppm=Cppm, Qm=Qm, Qr012=Qr012, qbreaks=qb,
                C_08=float(sol.sol(0.8 * x)[0]), C_x=float(sol.sol(x)[0]),
                C_don=float(sol.sol(U)[0]), Cmax=float(np.max(sol.y[0])),
                rms=float(np.max(np.abs(sol.rms_residuals))), n_nodes=int(sol.x.size))
    return Member(f'{variant}|{footing}', variant, footing, sol, coef, um, U, x, eta, Q, qbreaks=qb), info


# ---------------------------------------------------------------- instruments (moved here so the
# twins and controls import them without running the main script)
def rayleigh(m, u0, n_el, p=4):
    """Lowest Rayleigh quotient of J[k] = -(1/eta^2)(k_uu - 2k_u/u) + W'' k on the Dirichlet class,
    Galerkin linear FEM on [u0, U] with a geometric mesh toward u0 (k(u0) = k(U) = 0)."""
    a = np.geomspace(u0, m.um, n_el[0] + 1)
    b = np.linspace(m.um, m.U, n_el[1] + 1)[1:]
    nodes = np.unique(np.concatenate([a, b]))
    xg, wg = np.polynomial.legendre.leggauss(p)
    n = nodes.size
    K = np.zeros((n, n))
    M = np.zeros((n, n))
    for i in range(n - 1):
        x0, x1 = nodes[i], nodes[i + 1]
        h = x1 - x0
        xi = 0.5 * h * xg + 0.5 * (x0 + x1)
        w = 0.5 * h * wg
        C = m.C(xi); Q = m.Qin(xi)
        pp = (Q - C) / xi ** 2
        Wpp = 1.0 / (1.0 - np.abs(pp)) ** 2
        phi1 = (x1 - xi) / h; phi2 = (xi - x0) / h
        d1 = -1.0 / h; d2 = 1.0 / h
        wq = w / (m.eta ** 2 * xi ** 2)
        wn = w / xi ** 2
        K[i, i] += np.sum(wq * d1 * d1 + wn * Wpp * phi1 * phi1)
        K[i, i + 1] += np.sum(wq * d1 * d2 + wn * Wpp * phi1 * phi2)
        K[i + 1, i] += np.sum(wq * d2 * d1 + wn * Wpp * phi2 * phi1)
        K[i + 1, i + 1] += np.sum(wq * d2 * d2 + wn * Wpp * phi2 * phi2)
        M[i, i] += np.sum(wn * phi1 * phi1)
        M[i, i + 1] += np.sum(wn * phi1 * phi2)
        M[i + 1, i] += np.sum(wn * phi2 * phi1)
        M[i + 1, i + 1] += np.sum(wn * phi2 * phi2)
    idx = np.arange(1, n - 1)
    ev = sla.eigh(K[np.ix_(idx, idx)], M[np.ix_(idx, idx)], eigvals_only=True)
    return float(ev[0])


def elements(m, extra=()):
    xn = m.nodes_annulus()
    ann = xn[xn > m.um]
    inn = np.unique(np.concatenate([np.geomspace(1e-6 * m.um, m.um, 601), [m.um]]))
    brk = np.unique(np.concatenate([[0.0], inn, ann, [m.U], np.asarray(m.qbreaks, float),
                                    np.asarray(extra, float)]))
    return brk


def gauss_arrays(brk, ng):
    xg, wg = np.polynomial.legendre.leggauss(ng)
    lo, hi = brk[:-1], brk[1:]
    mid, half = 0.5 * (lo + hi), 0.5 * (hi - lo)
    X = (mid[:, None] + half[:, None] * xg[None, :]).ravel()
    W = (half[:, None] * wg[None, :]).ravel()
    return X, W


def Wstable(a):
    """W(p) = -|p| - log(1-|p|) = sum_{n>=2} |p|^n/n for a = |p| in [0,1): no cancellation."""
    out = np.zeros_like(a)
    t = a.copy()
    for n in range(2, 12):
        t = t * a
        out += t / n
    return out


def member_fields(m, X):
    C = m.C(X)
    Cu = m.Cu(X)
    Q = m.Qin(X)
    pp = (Q - C) / X ** 2
    ab = np.abs(pp)
    if np.any(ab >= 1.0):
        raise RuntimeError('|p| >= 1 at a quadrature node')
    return C, Cu, Q, pp, pp / (1 - ab), 1.0 / (1 - ab) ** 2


def test_functions(m):
    """12 Dirichlet test functions (phi(0)=phi(U)=0) + 4 free-end ones (2 with phi(U)!=0, 2 with phi(0)!=0).

    Every returned pair carries its exact support on the function object (`f.support = (a, b)`), so the
    quadrature's breakpoints are the true support endpoints and never a two-decimal reconstruction of them."""
    U, x = m.U, m.x
    TF = {}

    def s(u):
        return np.asarray(u, float) / U

    for (mm, nn) in ((1, 1), (1, 2), (2, 1), (2, 2)):
        f = (lambda mm, nn: (lambda u: s(u) ** mm * (1 - s(u)) ** nn))(mm, nn)
        df = (lambda mm, nn: (lambda u: (mm * s(u) ** (mm - 1) * (1 - s(u)) ** nn
                                        - nn * s(u) ** mm * (1 - s(u)) ** (nn - 1)) / U))(mm, nn)
        f.support = (0.0, U)
        TF['poly_%d_%d' % (mm, nn)] = ((f, df), 'dirichlet')
    for c, w in ((0.25, 0.10), (0.50, 0.12), (0.90, 0.05), (1.30 * x / U, 0.06)):
        a, b = (c - w) * U, (c + w) * U
        wu = w * U

        def bump(u, a=a, b=b, wu=wu):
            u = np.asarray(u, float)
            t = (u - 0.5 * (a + b)) / wu
            v = np.zeros_like(u)
            ins = np.abs(t) < 1
            v[ins] = np.exp(-1.0 / (1.0 - t[ins] ** 2))
            return v

        def dbump(u, a=a, b=b, wu=wu):
            u = np.asarray(u, float)
            t = (u - 0.5 * (a + b)) / wu
            v = np.zeros_like(u)
            ins = np.abs(t) < 1
            v[ins] = np.exp(-1.0 / (1.0 - t[ins] ** 2)) * (-2.0 * t[ins] / (1.0 - t[ins] ** 2) ** 2) / wu
            return v
        bump.support = (a, b)
        TF['cx_%.2f' % c] = ((bump, dbump), 'dirichlet')
    for f0, f1 in ((0.10, 0.30), (0.30, 0.60), (0.60, 0.90), (1.20 * x / U, 2.60 * x / U)):
        a, b = f0 * U, f1 * U

        def cpb(u, a=a, b=b):
            u = np.asarray(u, float)
            v = np.zeros_like(u)
            ins = (u > a) & (u < b)
            v[ins] = (u[ins] - a) ** 2 * (b - u[ins]) ** 2
            return v

        def dcpb(u, a=a, b=b):
            u = np.asarray(u, float)
            v = np.zeros_like(u)
            ins = (u > a) & (u < b)
            v[ins] = (2 * (u[ins] - a) * (b - u[ins]) ** 2 - 2 * (u[ins] - a) ** 2 * (b - u[ins]))
            return v
        cpb.support = (a, b)
        TF['cp_%.2f_%.2f' % (f0, f1)] = ((cpb, dcpb), 'dirichlet')
    # free-end probes (NOT part of the Dirichlet gate; they measure the boundary slots)
    f = lambda u: s(u)
    f.support = (0.0, U)
    TF['free_U_s'] = ((f, lambda u: np.ones_like(np.asarray(u, float)) / U), 'free_U')
    f = lambda u: s(u) ** 2
    f.support = (0.0, U)
    TF['free_U_s2'] = ((f, lambda u: 2 * s(u) / U), 'free_U')
    f = lambda u: (1 - s(u)) ** 2
    f.support = (0.0, U)
    TF['free_0_1ms'] = ((f, lambda u: -2 * (1 - s(u)) / U), 'free_0')
    return TF


def support_endpoints(m, TF):
    pts = []
    for nm, ((f, df), kind) in TF.items():
        sp = getattr(f, 'support', None)
        if sp is not None:
            pts += [float(sp[0]), float(sp[1])]
    return pts


def sign_roots(fun, lo, hi, n=40001):
    """Every sign change of a scalar function on a uniform scan, Brent-refined (breakpoints of |fun|).

    Sign changes are compared between the nearest NONZERO samples, so a scan point that lands exactly on a
    zero does not hide the kink of |fun| there; sign changes whose two bracketing values are below 1e-13 of
    the scan's own scale are numerical noise and are skipped."""
    u = np.linspace(lo, hi, n)
    v = np.asarray(fun(u), float)
    v[~np.isfinite(v)] = 0.0
    scale = float(np.max(np.abs(v))) if v.size else 0.0
    out = []
    nz = np.where(v != 0.0)[0]
    for i, j in zip(nz[:-1], nz[1:]):
        if np.sign(v[i]) == np.sign(v[j]):
            continue
        if scale > 0.0 and max(abs(v[i]), abs(v[j])) <= 1e-13 * scale:
            continue
        a, b = u[i], u[j]
        try:
            out.append(float(brentq(lambda t: float(fun(np.array([t]))[0]), a, b,
                                    xtol=1e-14, rtol=1e-14, maxiter=200)))
        except Exception:
            pass
    return out


def weak_form(m, TF, ng, brk):
    """dF[phi] and A[phi] on per-test element decompositions.

    The base decomposition is the member's own (spline nodes, the join, the record's shell edges and the
    charge's kinks); on top of it each test function contributes its exact support endpoints and every sign
    change of the two integrand pieces  base*phi_u  and  W'(p)*phi.  The absolute value in A is smooth only
    between those sign changes, so this is the decomposition on which the frozen 10-vs-20-node convergence
    check is meaningful.  The same decomposition is used at every node count."""
    out = {}
    for nm, ((f, df), kind) in TF.items():
        sp = getattr(f, 'support', (0.0, m.U))
        r1 = sign_roots(lambda t: (m.Cu(t) / (m.eta ** 2 * t ** 2)) * df(t), 0.0, m.U)
        r2 = sign_roots(lambda t: m.Wp(t) * f(t), 0.0, m.U)
        b = np.unique(np.concatenate([brk, [sp[0], sp[1]], np.asarray(r1, float), np.asarray(r2, float)]))
        b = b[(b >= 0.0) & (b <= m.U)]
        X, W = gauss_arrays(b, ng)
        C, Cu, Q, pp, Wp, Wpp = member_fields(m, X)
        base = Cu / (m.eta ** 2 * X ** 2)
        R4 = m.R4(X)
        fv, dfv = f(X), df(X)
        dF = float(np.sum(W * (base * dfv - Wp * fv)))
        A = float(np.sum(W * (np.abs(base * dfv) + np.abs(Wp * fv))))
        bulk = float(np.sum(W * R4 / (m.eta ** 2 * X ** 2) * fv))
        out[nm] = dict(dF=dF, A=A, ratio=abs(dF) / A if A > 0 else 0.0, bulk=bulk, kind=kind,
                       phi0=float(f(np.array([0.0]))[0]), phiU=float(f(np.array([m.U]))[0]),
                       n_elem=int(b.size - 1))
    return out



# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
