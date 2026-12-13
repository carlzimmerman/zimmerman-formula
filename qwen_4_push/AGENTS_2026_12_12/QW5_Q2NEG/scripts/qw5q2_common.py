#!/usr/bin/env python3
"""QW5_Q2NEG · shared record inputs, the named inner-family constructions, and the frozen battery.

Frozen criteria: FROZEN_CRITERIA.md (commit 80f3c76946).  Read-only record inputs only; no network.
Imported by scripts/qw5q2_solve.py, scripts/qw5q2_score.py and twins/*.py.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import runpy
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
RGK1 = REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule'
rgk = runpy.run_path(str(RGK1 / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGK1 / 'rgk1_layout.npz'))
RESULTS = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
STORED = json.loads((LANE.parent / 'QW5_CARRIER_NONHELD' / 'QW5_CARRIER_NONHELD_results.json').read_text())
MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC            # MKV1 conditional constant-stiffness benchmark
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
UIN_FRAC = 0.12                   # u1 = the record's first lensing edge
UM_FRAC = 0.20                    # u_m = the record's first shell outer edge
TOL_POS = -1e-15                  # fraction of max|rho|
TOL_DON = 1e-9
TOL_C = 1e-9
TOL_CP = 1e-8
TOL_CPP = 1e-6
TOL_Q = 1e-9
TOL_Q2FIT = 1e-9                  # four-term fit on u <= 1e-2 u_m
Q2_SCAN = [0.0, -1e-4, -1e-3, -3e-3, -5e-3, -1e-2, -2e-2, -5e-2, -1e-1]
N_POLY = [8, 9, 10, 11, 12]       # F1 degrees (N - 7 free coefficients)
KNOTS = {                         # F2 frozen interior knot sets (s = u/u_m)
    'K14': [0.10, 0.25, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90],
    'K16': [0.05, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95],
    'K18': [0.08, 0.16, 0.24, 0.32, 0.40, 0.48, 0.56, 0.64, 0.72, 0.80, 0.88, 0.96],
    'K22': list(np.linspace(0.05, 0.95, 16)),
    'K28': list(np.linspace(0.05, 0.95, 22)),
    'K34': list(np.linspace(0.05, 0.95, 28)),
}
DEG = 5                           # quintic B-splines (C^4)
ROOT_SCAN_HALF = 1e7
ROOT_SCAN_N = 20001
NIN, NAN = 20001, 40001           # frozen battery grid sizes

cuts = np.array(COMP['log10_Mb_edges'])
w_row = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(cuts, LOG10_MB)) - 1], float) / 10.0
shell_edges = np.array(COMP['shell_edges'], float)
donor_edges = COMP['donor_edges']
assert list(donor_edges) == [1, 3.5], 'the record donor edges are 1 and 3.5'


def vfrac(u, a, b):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u > a) & (u < b)
    out[m] = (u[m]**3 - a**3) / (b**3 - a**3)
    out[u >= b] = 1.0
    return out


def charge_factory(p, x_ta):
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
    u1 = UIN_FRAC * x
    U = X_DON * x
    feats = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 3.5]) * x
    feats = feats[(feats > u1) & (feats < U)]
    mesh = np.unique(np.concatenate([np.linspace(u1, U, n0), feats]))

    def ode(t, y):
        C, Cp = y
        pp = (Q(t) - C) / t**2
        a = np.abs(pp)
        den = np.where(a >= 1.0, np.nan, 1.0 - a)
        return np.vstack([Cp, 2.0 * Cp / t - eta * eta * (Q(t) - C) / den])

    def bc(ya, yb):
        return np.array([ya[0], yb[0]])

    yy = np.zeros((2, mesh.size))
    yy[0] = y0[0]
    yy[1] = y0[1]
    return solve_bvp(ode, bc, mesh, yy, tol=tol, max_nodes=300000)


def c4_of(q2, eta):
    """(K2): c4 = -eta^2 q2 / (4 (1-|q2|))."""
    return -eta**2 * q2 / (4.0 * (1.0 - abs(q2)))


class Cell:
    """One of the six record cells: variant c/m/p x footing canonical/alt."""

    def __init__(self, variant, footing, solve=True):
        i = int(np.argmin(abs(NODES['LMG'] - LOG10_MB)))
        j = int(np.argmin(abs(NODES['ZG'] - Z)))
        self.key = f'{variant}|{footing}'
        self.variant, self.footing = variant, footing
        self.params = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
        self.stored = RESULTS['rows'][self.key]['static']
        self.x = float(self.params['xta'])
        self.eta = MU_BENCH * float(self.params['rM'])
        self.a0 = A0[footing]
        self.Q = charge_factory(self.params, self.x)
        self.u1 = UIN_FRAC * self.x
        self.um = UM_FRAC * self.x
        self.U = X_DON * self.x
        self.sol = solve_annulus(self.Q, self.x, self.eta) if solve else None
        if solve:
            self.Cm = float(self.sol.sol(self.um)[0])
            self.Cpm = float(self.sol.sol(self.um)[1])
            self.Qm = float(self.Q(np.array([self.um]))[0])
            self.Q1 = float(self.Q(np.array([self.u1]))[0])
            # C_uu(u_m) exactly from (N4): C_uu = 2 C_u/u - eta^2 (Q-C)/(1-|p|)
            p_m = (self.Qm - self.Cm) / self.um**2
            self.p_m = p_m
            self.Cppm = 2.0 * self.Cpm / self.um - self.eta**2 * (self.um**2 * p_m / (1 - abs(p_m)))
            self.psi_m = self.Cpm / self.um**2
            knots_all = np.concatenate([np.asarray(k, float) for k in KNOTS.values()])
            kx = np.unique(knots_all) * self.um
            kx = kx[(kx > 0) & (kx < self.um)]
            mid = 0.5 * (kx[:-1] + kx[1:]) if kx.size > 1 else np.array([])
            inner = np.linspace(0.0, self.um, NIN + 1)[1:]
            g = np.unique(np.concatenate([inner, kx, mid]))
            keep = np.concatenate([[True], np.diff(g) > 1e-10 * self.um])
            self.grid_inner = g[keep]
            self.grid_ann = np.linspace(self.um, self.U, NAN)
            ua = self.grid_ann
            self.ann_C = self.sol.sol(ua)[0]
            self.ann_Cp = self.sol.sol(ua)[1]
            self.ann_Q = self.Q(ua)
            self.ann_p = (self.ann_Q - self.ann_C) / ua**2
            self.ann_rho = self.ann_Cp / (4 * np.pi * ua**2)


def bs_matrix(knots, deg, uq, der, um):
    """Quintic B-spline basis: derivative `der` with respect to u at the physical nodes uq."""
    uq = np.atleast_1d(np.asarray(uq, float))
    n = len(knots) - deg - 1
    c = np.eye(n)
    M = BSpline(knots, c, deg, extrapolate=False).derivative(der)(uq / um)
    return np.nan_to_num(np.asarray(M)) / um**der


class Basis:
    """A frozen linear space for C on [0, u_m] plus the eight frozen conditions (K1)-(K5)."""

    def __init__(self, kind, cell, n_or_knots, grid=None):
        self.kind = kind
        self.cell = cell
        um, eta = cell.um, cell.eta
        if kind == 'poly':
            self.N = int(n_or_knots)
            self.n = self.N + 1
            self.knots = None

            def Mfun(uq, der):
                s = np.atleast_1d(np.asarray(uq, float)) / um
                M = np.zeros((s.size, self.n))
                for k in range(self.n):
                    if k >= der:
                        M[:, k] = math.factorial(k) / math.factorial(k - der) * s**(k - der)
                return M / um**der
            self.M = Mfun
        else:
            self.knots = np.concatenate([[0.0] * (DEG + 1), np.sort(np.asarray(n_or_knots, float)),
                                         [1.0] * (DEG + 1)])
            self.n = len(self.knots) - DEG - 1

            def Mfun(uq, der):
                return bs_matrix(self.knots, DEG, uq, der, um)
            self.M = Mfun
        u1 = cell.u1
        A = np.zeros((8, self.n))
        A[0] = self.M(np.array([0.0]), 0)[0]
        A[1] = self.M(np.array([0.0]), 1)[0]
        A[2] = self.M(np.array([0.0]), 2)[0]
        A[3] = self.M(np.array([0.0]), 4)[0]
        A[4] = self.M(np.array([um]), 0)[0]
        A[5] = self.M(np.array([um]), 1)[0]
        A[6] = self.M(np.array([um]), 2)[0]
        A[7] = (self.M(np.array([u1]), 0)[0]
                + (2.0 / (u1 * eta**2)) * self.M(np.array([u1]), 1)[0]
                - (1.0 / eta**2) * self.M(np.array([u1]), 2)[0])
        self.A = A
        xq, wq = np.polynomial.legendre.leggauss(600)
        wq = 0.5 * wq
        D2 = self.M(0.5 * (xq + 1.0) * um, 2)
        with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
            self.G = ((D2 * wq[:, None]).T @ D2) * um      # int_0^{um} (C_uu)^2 du
        self.rank = int(np.linalg.matrix_rank(A))
        assert self.rank == 8, (self.rank, self.n)
        assert np.isfinite(self.A).all() and np.isfinite(self.G).all(), 'non-finite basis matrices'
        self.grid = grid
        self.Mg = None
        if grid is not None:
            self.Mg = (self.M(grid, 0), self.M(grid, 1), self.M(grid, 2))

    def kkt(self, rhs):
        n, A, G = self.n, self.A, self.G
        K = np.zeros((n + 8, n + 8))
        K[:n, :n] = 2 * G
        K[:n, n:] = A.T
        K[n:, :n] = A
        with np.errstate(all='ignore'):        # BLAS noise on the ill-conditioned monomial basis
            return np.linalg.solve(K, np.concatenate([np.zeros(n), rhs])), K

    def arrays(self, b, grid=None):
        if grid is None and self.Mg is not None:
            M = self.Mg
        else:
            g = np.asarray(grid, float)
            M = (self.M(g, 0), self.M(g, 1), self.M(g, 2))
        with np.errstate(all='ignore'):
            return M[0] @ b, M[1] @ b, M[2] @ b


def _energy_poly(coef, scale):
    """E = int_0^{scale} (C_uu)^2 du for C = sum coef_k s^k, s = u/scale (exact)."""
    kk = np.arange(np.asarray(coef).size)
    d2 = kk * (kk - 1)
    ex = np.add.outer(kk, kk) - 3
    with np.errstate(divide='ignore', invalid='ignore'):
        Gp = np.where(ex > 0, 1.0 / ex, 0.0)
    E = float((d2[:, None] * d2[None, :] * coef[:, None] * coef[None, :] * Gp).sum())
    return E / scale**3


class Member:
    """A constructed inner piece in a linear basis."""

    def __init__(self, basis, b, q2, res, cond, family):
        self.basis = basis
        self.b = b
        self.q2 = q2
        self.res = res
        self.cond = cond
        self.family = family
        self.cell = basis.cell
        self.support = basis.cell.um                  # the inner piece is defined on [0, support]
        self.join = basis.cell.um                     # where it meets the annulus
        self.join_ref = (basis.cell.Cm, basis.cell.Cpm, basis.cell.Cppm)
        self.inner_grid = basis.cell.grid_inner

    def arrays(self, u):
        return self.basis.arrays(self.b, grid=np.asarray(u, float))

    def _pack(self, u, C, Cp, Cpp, energy):
        Bv = (2.0 * Cp / u - Cpp) / self.cell.eta**2
        p = Bv / (u**2 + np.abs(Bv))
        return dict(u=u, C=C, Cp=Cp, Cpp=Cpp, B=Bv, p=p, Q=C + u**2 * p,
                    rho=Cp / (4 * np.pi * u**2), energy=energy)

    def derive(self, u):
        u = np.asarray(u, float)
        C, Cp, Cpp = self.arrays(u)
        return self._pack(u, C, Cp, Cpp, np.nan)

    def derive_grid(self):
        u = self.inner_grid
        C, Cp, Cpp = self.basis.arrays(self.b)
        if self.basis.kind == 'poly':
            E = _energy_poly(self.b, self.support)
        else:
            with np.errstate(all='ignore'):
                E = float(self.b @ self.basis.G @ self.b)
        return self._pack(u, C, Cp, Cpp, E)

    def Q_at(self, uu):
        return float(self.derive(np.array([uu], float))['Q'][0])

    def C_at(self, uu):
        return float(self.arrays(np.array([uu], float))[0][0])


def _Q_at_u1(cell, basis, b):
    u1 = cell.u1
    C, Cp, Cpp = basis.arrays(b, grid=np.array([u1]))
    C, Cp, Cpp = float(C[0]), float(Cp[0]), float(Cpp[0])
    Bv = (2 * Cp / u1 - Cpp) / cell.eta**2
    return C + u1**2 * Bv / (u1**2 + abs(Bv))


def linear_member(cell, basis, q2, family, iters=80, tol=1e-14):
    """F1/F2: the unique minimiser of int (C_uu)^2 over the affine set (K1)-(K5) in `basis`."""
    rhs = np.zeros(8)
    rhs[3] = 24.0 * c4_of(q2, cell.eta)
    rhs[4] = cell.Cm
    rhs[5] = cell.Cpm
    rhs[6] = cell.Cppm
    target = cell.Q1
    b = None
    res = np.inf
    K = None
    for _ in range(iters):
        rhs[7] = target
        sol, K = basis.kkt(rhs)
        b = sol[:basis.n]
        res = _Q_at_u1(cell, basis, b) - cell.Q1
        target -= res
        if abs(res) < tol * max(1.0, cell.Q1):
            break
    return Member(basis, b, q2, abs(res), float(np.linalg.cond(K)), family)


# --------------------------------------------------------------------------- F0 (the prior family)
def _f0_system(cell, q2):
    A = np.zeros((7, 8))
    for k in range(8):
        A[0, k] = 1.0 if k == 0 else 0.0
        A[1, k] = 1.0 if k == 1 else 0.0
        A[2, k] = 2.0 if k == 2 else 0.0
        A[3, k] = 1.0 if k == 4 else 0.0
        A[4, k] = 1.0
        A[5, k] = k
        A[6, k] = k * (k - 1) if k >= 2 else 0.0
    rhs = np.array([0.0, 0.0, 0.0, c4_of(q2, cell.eta) * cell.um**4, cell.Cm, cell.Cpm * cell.um,
                    cell.Cppm * cell.um**2])
    base = np.linalg.solve(A[:, :7], rhs)
    nul = -np.linalg.solve(A[:, :7], A[:, 7])
    return base, nul


def _f0_g(cell, base, nul, t):
    coef = np.append(base + nul * t, t)      # 8 coefficients a_0..a_7 in s = u/u_m
    s1 = cell.u1 / cell.um
    kk = np.arange(8)
    C1 = float((coef * s1**kk).sum())
    Cp1 = float((coef * kk * np.where(kk >= 1, s1**np.maximum(kk - 1, 0), 0.0)).sum()) / cell.um
    Cpp1 = float((coef * kk * (kk - 1) * np.where(kk >= 2, s1**np.maximum(kk - 2, 0), 0.0)).sum()) / cell.um**2
    Bv = (2 * Cp1 / cell.u1 - Cpp1) / cell.eta**2
    return C1 + cell.u1**2 * Bv / (cell.u1**2 + abs(Bv)) - cell.Q1


class PolyMember:
    """A member given by explicit coefficients in s = u/u_m (F0 and F3)."""

    def __init__(self, cell, coef_s, q2, um, kind):
        self.cell = cell
        self.coef = np.asarray(coef_s, float)
        self.q2 = q2
        self.kind = kind
        self.scale = um
        self.res = 0.0
        self.cond = 1.0
        self.family = kind
        self.support = um
        self.join = um
        self.join_ref = (cell.Cm, cell.Cpm, cell.Cppm)
        if abs(um - cell.um) < 1e-12 * cell.um:
            self.inner_grid = cell.grid_inner
        else:
            self.inner_grid = np.linspace(0.0, um, NIN + 1)[1:]
        # E[C] = int_0^{um} (C_uu)^2 du, exactly, from the coefficients in s = u/scale
        self.energy = _energy_poly(self.coef, self.scale)

    def arrays(self, u):
        s = np.asarray(u, float) / self.scale
        C = sum(self.coef[j] * s**j for j in range(self.coef.size))
        Cp = sum(j * self.coef[j] * s**(j - 1) for j in range(1, self.coef.size)) / self.scale
        Cpp = sum(j * (j - 1) * self.coef[j] * s**(j - 2) for j in range(2, self.coef.size)) / self.scale**2
        return C, Cp, Cpp

    def _pack(self, u, C, Cp, Cpp, energy):
        Bv = (2.0 * Cp / u - Cpp) / self.cell.eta**2
        p = Bv / (u**2 + np.abs(Bv))
        return dict(u=u, C=C, Cp=Cp, Cpp=Cpp, B=Bv, p=p, Q=C + u**2 * p,
                    rho=Cp / (4 * np.pi * u**2), energy=energy)

    def derive(self, u):
        u = np.asarray(u, float)
        C, Cp, Cpp = self.arrays(u)
        return self._pack(u, C, Cp, Cpp, np.nan)

    def derive_grid(self):
        u = self.inner_grid
        C, Cp, Cpp = self.arrays(u)
        return self._pack(u, C, Cp, Cpp, float(self.energy))

    def Q_at(self, uu):
        return float(self.derive(np.array([uu], float))['Q'][0])

    def C_at(self, uu):
        return float(self.arrays(np.array([uu], float))[0][0])


def _f0_g_vec(cell, base, nul, ts):
    """Vectorised _f0_g over the root scan (8 x N coefficient array)."""
    coef = np.zeros((8, ts.size))
    coef[:7] = base[:, None] + nul[:, None] * ts[None, :]
    coef[7] = ts
    s1 = cell.u1 / cell.um
    kk = np.arange(8)
    C1 = (coef * s1**kk[:, None]).sum(axis=0)
    Cp1 = (coef * (kk * np.where(kk >= 1, s1**np.maximum(kk - 1, 0), 0.0))[:, None]).sum(axis=0) / cell.um
    Cpp1 = (coef * (kk * (kk - 1) * np.where(kk >= 2, s1**np.maximum(kk - 2, 0), 0.0))[:, None]).sum(axis=0) / cell.um**2
    Bv = (2 * Cp1 / cell.u1 - Cpp1) / cell.eta**2
    return C1 + cell.u1**2 * Bv / (cell.u1**2 + np.abs(Bv)) - cell.Q1


def f0_member(cell, q2):
    """F0: QW5_INNER_MATCH's degree-7 construction and root rule, verbatim."""
    base, nul = _f0_system(cell, q2)
    ts = np.linspace(-ROOT_SCAN_HALF, ROOT_SCAN_HALF, ROOT_SCAN_N)
    g = _f0_g_vec(cell, base, nul, ts)
    sgn = np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]
    roots = []
    for i in sgn:
        try:
            roots.append(float(brentq(lambda t: _f0_g(cell, base, nul, t), ts[i], ts[i + 1],
                                      xtol=1e-15, rtol=1e-15, maxiter=600)))
        except Exception:
            pass
    roots = sorted(roots, key=abs)
    if not roots:
        return None, 0
    return PolyMember(cell, np.append(base + nul * roots[0], roots[0]), q2, cell.um, 'F0'), len(sgn)


def f3_member(cell, q2):
    """F3: the degree-6 carrier on [0,u1] matching the annulus's OWN inner face at 0.12 x_ta.
    C(0)=C_u(0)=C_uu(0)=0, C_uuuu(0)=24 c4, C(u1)=0, C_u(u1)=(C_ann)_u(u1), C_uu(u1)=(C_ann)_uu(u1)."""
    u1 = cell.u1
    b0 = float(cell.sol.sol(u1)[1])
    # C_uu(u1) EXACTLY from (N4) with C(u1) = 0 and Q(u1) = Q_rec(u1): 2 C_u/u - eta^2 (Q-C)/(1-|p|)
    p1 = float(cell.Q1) / u1**2
    b1 = 2.0 * b0 / u1 - cell.eta**2 * float(cell.Q1) / (1.0 - abs(p1))
    A = np.zeros((7, 7))
    rhs = np.zeros(7)
    for k in range(7):
        A[0, k] = 1.0 if k == 0 else 0.0
        A[1, k] = 1.0 if k == 1 else 0.0
        A[2, k] = 2.0 if k == 2 else 0.0
        A[3, k] = 24.0 if k == 4 else 0.0
        A[4, k] = u1**k
        A[5, k] = k * u1**(k - 1) if k >= 1 else 0.0
        A[6, k] = k * (k - 1) * u1**(k - 2) if k >= 2 else 0.0
    rhs[:] = [0.0, 0.0, 0.0, 24.0 * c4_of(q2, cell.eta), 0.0, b0, b1]
    coef_u = np.linalg.solve(A, rhs)
    cs = np.array([coef_u[k] * u1**k for k in range(7)])
    m = PolyMember(cell, cs, q2, u1, 'F3')
    m.join = u1
    m.join_ref = (float(cell.sol.sol(u1)[0]), b0, b1)     # C, C_u, C_uu of the annulus at u1
    return m



# --------------------------------------------------------------------------- the frozen battery
SHELLS_X = np.array(shell_edges, float)          # the record's own shell edges in x_ta


def q2_fit(cell, member, frac=1e-2, terms=4):
    """The u^2 coefficient of a four-term (u^2..u^5) fit of Q_in on u <= frac * u_m (frozen Z1a)."""
    u = np.asarray(cell.grid_inner, float)
    m = (u > 0) & (u <= frac * cell.um)
    uu = u[m]
    QQ = member.derive(uu)['Q']
    M = np.vstack([uu**k for k in range(2, 2 + terms)]).T
    cf = np.linalg.lstsq(M, QQ, rcond=None)[0]
    return cf, float(np.max(np.abs(M @ cf - QQ))), uu


def Q_of_raw(cell, u, C, Cp, Cpp):
    """The carrier-first inversion at a point: Q = C + u^2 B/(u^2+|B|)."""
    Bv = (2.0 * Cp / u - Cpp) / cell.eta**2
    return float(C + u**2 * Bv / (u**2 + abs(Bv))), float(Bv / (u**2 + abs(Bv)))


def composite(cell, member):
    """The FULL member arrays on the frozen composite grid (inner piece + the annulus above its join).
    For F0/F1/F2 the inner piece ends at u_m and the annulus is cell.grid_ann.  For F3 the inner piece
    ends at u1 = 0.12 x_ta, so the annulus is evaluated from u1 (its own inner face), not from u_m."""
    d = member.derive_grid()
    u_ann = np.linspace(member.support, cell.U, NAN)
    C_ann = cell.sol.sol(u_ann)[0]
    Cp_ann = cell.sol.sol(u_ann)[1]
    Q_ann = cell.Q(u_ann)
    p_ann = (Q_ann - C_ann) / u_ann**2
    rho_ann = Cp_ann / (4 * np.pi * u_ann**2)
    return dict(u=np.concatenate([d['u'], u_ann[1:]]),
                C=np.concatenate([d['C'], C_ann[1:]]),
                Cp=np.concatenate([d['Cp'], Cp_ann[1:]]),
                Q=np.concatenate([d['Q'], Q_ann[1:]]),
                p=np.concatenate([d['p'], p_ann[1:]]),
                rho=np.concatenate([d['rho'], rho_ann[1:]]),
                inner=d)


def _poly_coeffs_u(member, a, b, nd):
    """Unused helper retained for reference: local coefficients of a polynomial piece on [a,b]."""
    t = np.cos(np.pi * (np.arange(nd + 1) + 0.5) / (nd + 1))
    uu = 0.5 * (a + b) + 0.5 * (b - a) * t
    C = np.asarray(member.arrays(uu)[0], float)
    s = (uu - a) / (b - a)
    V = np.vander(s, nd + 1, increasing=True)
    cs = np.linalg.solve(V, C)                      # C = sum cs_j s^j
    h = b - a
    c = np.zeros(nd + 1)
    for j in range(nd + 1):
        for k in range(j + 1):
            c[k] += cs[j] * math.comb(j, k) * (-a)**(j - k) / h**j
    return c


def identity_integral(cell, member):
    """int_0^{join} p/(1-|p|) du, with the cancellation-prone origin handled exactly.

    p/(1-|p|) = B/u^2 = (2 C_u/u - C_uu)/(eta^2 u^2).  Near u = 0 the two terms cancel to O(u^2),
    so a direct quadrature of that difference loses digits.  Two exact rewrites remove the problem:

    (i) polynomial families (F0, F1, F3): with s = u/scale and C = sum a_k s^k,
        B/u^2 = sum_k a_k (3k - k^2) s^{k-4} / scale^4, a polynomial in s of degree <= 4 evaluated
        from the SOLVED coefficients (K1 gives a_0 = a_1 = a_2 = 0, so no s^-2 term);
    (ii) B-splines: the first knot interval carries a_2 = 0 (K1), so B/u^2 is exactly linear there
        and is integrated from its two endpoint values; the remaining intervals use a 12-point
        Gauss rule on the smooth integrand.

    The identity (I1) is then verified to <= 1e-13 relative on every constructed member
    (DEPARTURES D3 records the earlier under-resolved uniform-trapezoid version)."""
    eta2 = cell.eta**2
    xq, wq = np.polynomial.legendre.leggauss(12)
    if isinstance(member, Member) and member.basis.kind == 'spline':
        s = member.basis.knots
        edges = np.unique(np.concatenate([[0.0], s[(s > 0) & (s < 1.0)], [1.0]])) * member.support
        a, b = edges[0], edges[1]
        p0 = member.q2 / (1.0 - abs(member.q2))          # p(0+)/(1-|p(0+)|) = -4 c4 / eta^2
        pb = float(member.derive(np.array([b]))['p'][0])
        I = (b - a) * 0.5 * (p0 + pb / (1.0 - abs(pb)))
        for a2, b2 in zip(edges[1:-1], edges[2:]):
            if b2 - a2 <= 0:
                continue
            uu = 0.5 * (a2 + b2) + 0.5 * (b2 - a2) * xq
            C, Cp, Cpp = member.arrays(uu)
            f = (2.0 * Cp / uu - Cpp) / eta2 / uu**2
            I += 0.5 * (b2 - a2) * float(wq @ f)
        return float(I), 0.0
    # polynomial family (F0, F1, F3): exact from the solved coefficients in s = u/scale
    scale = member.support
    coef = member.coef if isinstance(member, PolyMember) else member.b
    kk = np.arange(coef.size)
    qk = (3 * kk - kk * kk) * coef / (eta2 * scale**4)
    uu = 0.5 * scale * (1.0 + xq)
    ss = uu / scale
    f = np.zeros_like(ss)
    for k in range(4, coef.size):
        if qk[k] != 0.0:
            f += qk[k] * ss**(k - 4)
    return 0.5 * scale * float(wq @ f), 0.0


def battery(cell, member, full=True):
    """Z1a, Z2, Z3, Z4, Z5, Z6, Z7, Z8 on the FULL member (frozen order).
    full=False skips the (expensive) exact identity integral, a diagnostic only."""
    out = {}
    d = composite(cell, member)
    u, C, Cp, Q, p, rho = d['u'], d['C'], d['Cp'], d['Q'], d['p'], d['rho']
    x, u1, um, U = cell.x, cell.u1, cell.um, cell.U
    T = 1.0 + Q
    ac = p / (1 - np.abs(p)) - T / u**2
    rho_abs = float(np.max(np.abs(rho))) + 1e-300
    ui = d['inner']['u']

    # ---- Z1 charge-density sign  (frozen: fit |q2_fit - q2_target| <= 1e-9 ; |Q(0)| <= 1e-15 ;
    #      2 q2 = Q_u(0+) < 0).  The exact (O2) identity is reported beside the frozen fit estimator.
    cf, res_fit, uu = q2_fit(cell, member)
    q2f = float(cf[0])
    Q_at_0 = float(member.arrays(np.array([0.0]))[0][0])      # Q(0) = C(0) since u^2 p -> 0
    beta_m = -4.0 * c4_of(member.q2, cell.eta) / cell.eta**2
    q2_exact = beta_m / (1.0 + abs(beta_m))                     # (O2), exact for every C^2 carrier here
    z1a_fit = bool(abs(q2f - member.q2) <= TOL_Q2FIT)
    z1a_Q0 = bool(abs(Q_at_0) <= 1e-15)
    z1a_sign = bool(2.0 * member.q2 < 0.0)
    z1a = bool(z1a_fit and z1a_Q0 and z1a_sign)
    neg = d['inner']['Q'] < 0
    out.update(Z1a=z1a, Z1a_fit=z1a_fit, Z1a_Q0=z1a_Q0, Z1a_sign=z1a_sign,
               Z1a_exact=bool(abs(q2_exact - member.q2) <= 1e-12 and z1a_Q0 and z1a_sign),
               q2_fit=q2f, q2_exact=float(q2_exact), fit_dev=abs(q2f - member.q2),
               fit_ok=z1a_fit, q3_fit=float(cf[1]), q4_fit=float(cf[2]), fit_resid=res_fit,
               Q_at_0=Q_at_0, u_z=float(ui[neg][-1]) if neg.any() else 0.0,
               Qmin=float(d['inner']['Q'].min()), Qmin_at=float(ui[int(np.argmin(d['inner']['Q']))]))
    dQ = np.gradient(d['inner']['Q'], ui)
    out['Z1b_min_Q_u'] = float(dQ.min())
    out['Z1b'] = bool(dQ.min() >= -1e-12)

    # ---- Z3 the two-radius nondecreasing-carrier test FIRST among the physical tests
    m3 = (u >= 0.8 * x) & (u <= x)
    C08 = float(np.interp(0.8 * x, u, C))
    Cx = float(np.interp(x, u, C))
    out.update(C_08=C08, C_x=Cx, ratio=C08 / Cx, rho_min_08=float(rho[m3].min()))
    out['Z3'] = bool(out['rho_min_08'] >= TOL_POS * rho_abs and Cx >= C08)

    # ---- Z2 positivity on (0, x_ta]
    m2 = u <= x
    out['rho_min_x'] = float(rho[m2].min())
    out['Z2'] = bool(out['rho_min_x'] >= TOL_POS * rho_abs)

    # ---- Z4 endpoints (exact at u = 0 and u = U, not by grid interpolation)
    C_at0 = float(member.arrays(np.array([0.0]))[0][0])
    Cmax = float(np.max(C))
    Cdon = float(cell.ann_C[-1])        # the annulus's own outer face (C = 0 there)
    out.update(C_0=C_at0, C_don=Cdon, C_max=Cmax,
               C_max_at_x=float(u[int(np.argmax(C))] / x), p_absmax=float(np.max(np.abs(p))))
    out['Z4'] = bool(abs(C_at0) <= 1e-12 and abs(Cdon) <= TOL_DON * max(1.0, Cmax)
                     and out['p_absmax'] < 1.0)

    # ---- Z5 matched donors
    ua, Ca, Cpa = cell.grid_ann, cell.ann_C, cell.ann_Cp
    idx = int(np.argmax(Ca))
    negz = np.where((np.arange(ua.size) > idx) & (Cpa < 0))[0]
    x_z = float(ua[negz[0]]) if negz.size else float('nan')
    out.update(x_z=x_z, x_z_over_x=(x_z / x if np.isfinite(x_z) else None))
    out['Z5'] = bool(abs(Cdon) <= TOL_DON * max(1.0, Cmax) and np.isfinite(x_z) and x_z >= x)

    # ---- Z6 non-held audit
    m6 = u <= x
    out['frac_nonheld'] = float(np.mean(np.abs(ac[m6]) / cell.a0 > 1e-6))
    m6b = (u >= 0.12 * x) & (u <= x)
    out['ac_med'] = float(np.median(np.abs(ac[m6b])))
    out['ac_max'] = float(np.max(np.abs(ac[m6b])))
    out['Z6'] = bool(out['frac_nonheld'] == 1.0 and out['ac_max'] > 1e-6 * cell.a0)
    i08 = int(np.argmin(abs(u - 0.8 * x)))
    ix = int(np.argmin(abs(u - x)))
    out['f_08'] = float(-ac[i08] / (T[i08] / u[i08]**2))
    out['f_x'] = float(-ac[ix] / (T[ix] / u[ix]**2))
    out['f_don'] = float(-ac[-1] / (T[-1] / u[-1]**2))

    # ---- Z8 matching at the member's OWN join (u_m for F0/F1/F2, u1 for F3)
    jC, jCp, jCpp = member.arrays(np.array([member.join]))
    rC, rCp, rCpp = member.join_ref
    out.update(dC=abs(float(jC[0]) - rC), dCp=abs(float(jCp[0]) - rCp),
               dCpp=abs(float(jCpp[0]) - rCpp))
    out['Z8'] = bool(out['dC'] <= TOL_C * max(1.0, abs(rC))
                     and out['dCp'] <= TOL_CP * (1.0 + abs(rCp))
                     and out['dCpp'] <= TOL_CPP * (1.0 + abs(rCpp)))

    # ---- Z7 shell totals (frozen LAST): Q at 0.12 and 0.20, and the record's own 5 shell increments
    Cin, Cpin, Cppin = member.arrays(np.array([u1, um, U]))
    if u1 <= member.support:
        Q_u1, _ = Q_of_raw(cell, u1, Cin[0], Cpin[0], Cppin[0])
    else:
        Q_u1 = float(cell.Q(np.array([u1]))[0])
    if um <= member.support:
        Q_um, p_um = Q_of_raw(cell, um, Cin[1], Cpin[1], Cppin[1])
    else:
        Q_um = float(cell.Q(np.array([um]))[0])
        p_um = (Q_um - float(cell.Cm)) / um**2
    out.update(Q_u1=float(Q_u1), Q_um=float(Q_um), p_um=float(p_um),
               dQ_u1=abs(Q_u1 - cell.Q1) / max(1.0, cell.Q1),
               dQ_um=abs(Q_um - cell.Qm) / max(1.0, cell.Qm))
    # increments over the record's own shell edges, member vs the record's own charge
    def Qmember(w):
        return member.Q_at(w) if w <= member.support else float(cell.Q(np.array([w]))[0])
    inc_m, inc_r = [], []
    for a, b in zip(SHELLS_X[:-1], SHELLS_X[1:]):
        inc_m.append(Qmember(b * x) - Qmember(a * x))
        qa, qb = cell.Q(np.array([a * x, b * x]))
        inc_r.append(float(qb - qa))
    out['inc_member'] = inc_m
    out['inc_record'] = inc_r
    out['inc_dev'] = float(max(abs(p_ - q_) for p_, q_ in zip(inc_m, inc_r)))
    # the donor edge: the member must still carry the record's matched debit
    qd = cell.Q(np.array([donor_edges[0] * x, donor_edges[1] * x]))
    out['donor_member'] = Qmember(donor_edges[1] * x) - Qmember(donor_edges[0] * x)
    out['donor_record'] = float(qd[1] - qd[0])
    out['Z7'] = bool(out['dQ_u1'] <= TOL_Q and out['dQ_um'] <= TOL_Q and out['inc_dev'] <= 1e-12
                     and abs(out['donor_member'] - out['donor_record']) <= 1e-9)

    # ---- diagnostics (not gated)
    I, tail = identity_integral(cell, member)
    if isinstance(member, Member):
        psi0 = float(member.basis.M(np.array([0.0]), 3)[0] @ member.b) / 2.0   # 3 c3 = C_uuu(0)/2
        mc = float(np.max(np.abs(member.b)))
    else:
        psi0 = 3.0 * float(member.coef[3]) / member.scale**3                   # 3 c3 = C_uuu(0)/2
        mc = float(np.max(np.abs(member.coef)))
    out['rho0'] = float(d['inner']['rho'][0])
    out['c3'] = psi0 / 3.0
    out['psi0'] = psi0
    out['max_abs_coef'] = mc
    out['I_pol'] = I
    psi_join = float(member.join_ref[1]) / member.support**2      # psi at the member's own join
    out['psi_join'] = psi_join
    out['ident_resid'] = abs(psi0 - psi_join - cell.eta**2 * I) / (1.0 + abs(psi0))
    out['ident_tail_bound'] = tail
    ug2 = np.linspace(0.02 * member.support, member.support, 2001)
    d2 = member.derive(ug2)
    psi_u = (d2['Cpp'] - 2.0 * d2['Cp'] / ug2) / ug2**2
    loc = psi_u + cell.eta**2 * d2['p'] / (1 - np.abs(d2['p']))
    out['ident_local'] = float(np.max(np.abs(loc) / (1.0 + np.abs(psi_u))))
    # certificate premises (THEORY.md's 99% bound), all measured, none gated
    q096 = float(cell.Q(np.array([0.96 * x]))[0])
    out['q096'] = q096
    out['T_x'] = float(1.0 + np.interp(x, u, Q))
    out['T1q'] = out['T_x'] - 1.0 - q096
    out['p_x'] = float(abs(np.interp(x, u, p)))
    mfin = u >= 0.96 * x
    out['rho_final'] = float(rho[mfin].min())
    out['energy'] = float(d['inner']['energy'])
    out['res'] = float(member.res)
    out['family'] = member.family
    out['q2'] = member.q2
    return out

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
