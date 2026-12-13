#!/usr/bin/env python3
"""QW5_INNER_MATCH shared helpers for the twins/controls and the two-radius demonstrations.

Read-only record inputs; no network.  Imported by twins/T*.py and twins/controls/C*.py (and by
scripts/qw5im_twins.py through sys.path).  Nothing here is imported by the two main scripts, which are
standalone on purpose (the parent re-runs each script on its own).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq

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
MU_BENCH = 198.0 / MPC
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
EDGES = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])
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
    out[m] = (u[m]**3 - a**3) / (b**3 - a**3)
    out[u >= b] = 1.0
    return out


def cell(variant='c', footing='canonical'):
    i = int(np.argmin(abs(NODES['LMG'] - LOG10_MB)))
    j = int(np.argmin(abs(NODES['ZG'] - Z)))
    p = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    st = RESULTS['rows'][f'{variant}|{footing}']['static']
    return p, st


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


def derivs(u, coef, um):
    ss = np.asarray(u, float) / um
    C = sum(c * ss**k for k, c in enumerate(coef))
    Cp = sum(k * c * ss**(k - 1) for k, c in enumerate(coef) if k >= 1) / um
    Cpp = sum(k * (k - 1) * c * ss**(k - 2) for k, c in enumerate(coef) if k >= 2) / um**2
    return C, Cp, Cpp


def QofC(u, coef, um, eta):
    C, Cp, Cpp = derivs(u, coef, um)
    B = (2.0 * Cp / u - Cpp) / eta**2
    pp = B / (u * u + np.abs(B))
    return C + u**2 * pp, pp, B, C, Cp


def build_poly(um, Cm, Cpm, Cppm, a4, t):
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
    b[:] = [0.0, 0.0, 0.0, a4, Cm, Cpm * um, Cppm * um**2]
    return np.linalg.solve(A[:, :7], b - A[:, 7] * t).tolist() + [t]


def endpoint_data(sol, Q, um, eta):
    Cm = float(sol.sol(um)[0])
    Cpm = float(sol.sol(um)[1])
    Qm = float(Q(np.array([um]))[0])
    pm = (Qm - Cm) / um**2
    Bm = um**2 * pm / (1 - abs(pm))
    Cppm = 2.0 * Cpm / um - eta**2 * Bm
    return Cm, Cpm, Cppm, Qm


def find_roots(um, Cm, Cpm, Cppm, a4, Qr012, eta, half=1e7, n=20001):
    def g(t):
        coef = build_poly(um, Cm, Cpm, Cppm, a4, t)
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
    return sorted(roots, key=abs)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
