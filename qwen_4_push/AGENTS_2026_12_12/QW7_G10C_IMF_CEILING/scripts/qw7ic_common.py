#!/usr/bin/env python3
"""QW7_G10C_IMF_CEILING shared machinery.

Reuses, READ-ONLY:
  * qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/scripts/qw5mvl_common.py  (the stored member,
    the record's projection m2d_dim, the record's estimator f_DM = m2d/(1+m2d));
  * astra_63_push/core/test_core.py  (the record's f = 1 central-redistribution construction and its
    independent cylinder projector `cylinder`);
  * qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/scripts/qw6ssi_common.py  (the extended-baryon
    law arms and the AC arm, imported only by the controls).

New here: the definitional bookkeeping (A: 1-F on M_E; B: m2d/(1+m2d)), the identity in both
definitions, the identity floor, the budget bound, and the f = 1 construction with its Plummer scale
exposed (scale = 1/eta reproduces astra's profile exactly).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[4]
_Q5DIR = REPO / 'qwen_4_push' / 'AGENTS_2026_12_12' / 'QW5_MEMBER_VS_LENS' / 'scripts'
_Q6DIR = REPO / 'qwen_4_push' / 'AGENTS_2026_12_12' / 'QW6_SLACS_SERSIC_IMF' / 'scripts'
_ASTRA = REPO / 'astra_63_push' / 'core'
for _p in (str(_Q5DIR), str(_Q6DIR), str(_ASTRA)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import qw5mvl_common as Q5                       # noqa: E402  (the record's estimator + stored member)
import test_core as TC                           # noqa: E402  (astra's f = 1 construction + cylinder)

LANE = Path(__file__).resolve().parent.parent
ASTRA_RESULTS = _ASTRA / 'results.json'
Q5DIR, Q6DIR, ASTRA = _Q5DIR, _Q6DIR, _ASTRA

# ---------------------------------------------------------------- frozen constants (FROZEN_CRITERIA §3-§6)
ALPHA_IMF = 1.75
TARGET_SAL, TARGET_CHAB = 0.310, 0.605
TARGET_ID = 1.0 - (1.0 - TARGET_SAL) / ALPHA_IMF          # 0.6057142857142858
FLOOR = 1.0 - 1.0 / ALPHA_IMF                            # 0.4285714285714286
QSHARE = 5.41                                            # the fitted cold share, units of M_b
BUDGET = QSHARE / (1.0 + QSHARE)                         # 84.399...% : all charge inside R_E
BAND = 0.05
KNIFE = 0.010                                            # 1.0 point
FOOTINGS = ('canonical', 'alt')
IMFS = ('chabrier', 'salpeter')
VARIANTS = ('c', 'm', 'p')


# ---------------------------------------------------------------- the identity in both definitions
def chab_from_salp(f_s):
    """DEFINITION A identity: f_Chab = 1 - (1 - f_Salp)/alpha  (exact for fixed M_E and fixed M_dark)."""
    return 1.0 - (1.0 - float(f_s)) / ALPHA_IMF


def salp_from_chab(f_c):
    """Inverse of the A identity: f_Salp = 1 - alpha (1 - f_Chab)."""
    return 1.0 - ALPHA_IMF * (1.0 - float(f_c))


def salp_from_chab_B(f_c):
    """DEFINITION B with a SHARED physical dark mass: 1/f_Salp = 1 + alpha (1/f_Chab - 1)."""
    return 1.0 / (1.0 + ALPHA_IMF * (1.0 / float(f_c) - 1.0))


def identity_residual(f_c, f_s):
    """residual = f_Chab - (1 - (1 - f_Salp)/1.75), the record's own test, band 0.05."""
    return float(f_c) - chab_from_salp(f_s)


def pair_verdict(f_c, f_s, band=BAND):
    return 'CONSISTENT' if abs(identity_residual(f_c, f_s)) <= band else 'INCONSISTENT'


def floor_verdict(f_c):
    return 'ABOVE-FLOOR' if float(f_c) >= FLOOR else 'BELOW-FLOOR'


# ---------------------------------------------------------------- the f = 1 construction
def f1_profile(m, fraction=1.0, scale=None):
    """astra_63_push/core/test_core.py::profile, with the Plummer scale exposed.

    Inside L = 0.12 x_ta the whole `fraction * 5.41` cold share is put in a Plummer cumulative of
    scale s (default 1/eta, exactly astra's choice) normalised at L; the balance
    h^2 u^2/(2(u+h)^2) is chosen so the inner cumulative at L equals Q_stored(L).  Charge, shells and
    debit at u > L are unchanged, so this is a REDISTRIBUTION: the total inside L is Q_stored(L) at
    every fraction.  Returns (inner, derivative, meta).
    """
    L = float(m['u1'])
    edge = float(m['Q'](np.array([L]))[0])
    mass = float(fraction) * QSHARE
    s = (1.0 / float(m['eta'])) if scale is None else float(scale)
    a = math.sqrt(2.0 * (edge - mass))
    if not 0.0 < a < L:
        raise ArithmeticError('infeasible inner budget: edge %.6f mass %.6f' % (edge, mass))
    h = L * a / (L - a)
    A = h * h / 2.0
    norm = mass * (1.0 + (s / L) ** 2) ** 1.5

    def inner(u):
        return A * (u / (u + h)) ** 2 + norm * u ** 3 / (u * u + s * s) ** 1.5

    def derivative(u):
        return 2.0 * A * h * u / (u + h) ** 3 + 3.0 * norm * u ** 2 * s * s / (u * u + s * s) ** 2.5

    if abs(float(inner(np.array([L]))[0]) - edge) > 1e-10:
        raise ArithmeticError('edge mass mismatch')
    return inner, derivative, dict(L=L, edge=edge, mass=mass, scale=s, a=a, h=h, A=A, norm=norm,
                                   fraction=float(fraction))


def composite(m, inner, derivative):
    """The assembled charge of the f = 1 construction on (0, umax]: inner below L, stored above."""
    L = float(m['u1'])

    def Q(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        lo = u < L
        if np.any(lo):
            out[lo] = inner(u[lo])
        if np.any(~lo):
            out[~lo] = m['Q'](u[~lo])
        return out

    def Qu(u):
        u = np.asarray(u, float)
        out = np.empty_like(u)
        lo = u < L
        if np.any(lo):
            out[lo] = derivative(u[lo])
        if np.any(~lo):
            out[~lo] = m['Qu'](u[~lo])
        return out

    knots = np.unique(np.concatenate([np.asarray(m['knots'], float), [L, 1e-5]]))
    knots = knots[(knots > 0) & (knots <= float(m['umax']))]
    return Q, Qu, knots


# ---------------------------------------------------------------- the two projection routes
def radii(m, foot, imf, lenses):
    """u_E per lens for the given IMF: R_E / r_M(10^logM), both in the lens's own units."""
    lm = 'lMc' if imf == 'chabrier' else 'lMs'
    return np.array([d['RE'] * Q5.KPC / Q5.r_M(10.0 ** d[lm], foot) for d in lenses])


def project_astra(m, inner, derivative, R):
    """Route 1: astra's own cylinder projector (substitution u^2 = R^2 + z^2)."""
    L = float(m['u1'])
    cuts = np.unique([L, *[u for u in m['knots'] if u > L], m['umax']])
    outer = TC.cylinder(m['Q'], m['Qu'], R, cuts, 128) - TC.cylinder(m['Q'], m['Qu'], R, [L], 128)
    return outer + TC.cylinder(inner, derivative, R, [L], 128)


def project_lane(m, inner, derivative, R):
    """Route 2: the lane's own projector, qw5mvl_common.m2d_dim on the assembled charge."""
    Q, Qu, knots = composite(m, inner, derivative)
    prof = dict(Q=Q, Qu=Qu, umax=float(m['umax']), knots=knots,
                C=lambda u: np.zeros_like(np.asarray(u, float)),
                Cu=lambda u: np.zeros_like(np.asarray(u, float)))
    return np.array([Q5.m2d_dim(prof, float(r), ngl=128) for r in R])


def f_of_m(mvals):
    mvals = np.asarray(mvals, float)
    return mvals / (1.0 + mvals)


def med(vals):
    return float(np.median(np.asarray(vals, float)))


def pct(x):
    return 100.0 * float(x)


# ---------------------------------------------------------------- frozen targets, printed once
def banner(tag, extra=''):
    print('=' * 112)
    print('QW7_G10C_IMF_CEILING  ·  %s' % tag)
    print('=' * 112)
    if extra:
        print(extra)
    print('identity  f_Chab = 1 - (1 - f_Salp)/%.2f   target pair (%.4f Salpeter, %.7f Chabrier)'
          % (ALPHA_IMF, TARGET_SAL, TARGET_ID))
    print('identity floor 1 - 1/alpha = %.7f ; budget bound 5.41/(1+5.41) = %.7f' % (FLOOR, BUDGET))
    print('footings never pooled: canonical a0 = %.15e, alt a0 = %.15e m/s^2'
          % (Q5.A0['canonical'], Q5.A0['alt']))


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
