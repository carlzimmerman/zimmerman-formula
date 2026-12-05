#!/usr/bin/env python3
"""BL2D3 equations of state h = F'(Pi): sound speed c(Pi) = sqrt(Pi h'(Pi)), Riemann function
phi(Pi) = int_0^Pi c(p) / p dp and its inverse. Written for this lane from the definitions in
closure_2026_11_06/BL3_blend_3d/bl3.py:24-47 and the AC21 iter_6 form.json pieces (f'' on [0, 1], f'(q) = q above).
No code from BL2D2. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FORM = json.load(open(os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay",
                                   "form.json")))
_q, _t = sp.Symbol("q"), sp.Symbol("t")
PIECES = []  # (lo, hi, coeffs of f'' in t = q - lo, coeffs of f''' in t)
SYM_PIECES = []
for lo, hi, e in FORM["pieces"]:
    lo_, hi_ = sp.Rational(lo), sp.Rational(hi)
    ex = sp.sympify(e, locals={"q": _q})
    SYM_PIECES.append((lo_, hi_, ex))
    sh = sp.expand(ex.subs(_q, _t + lo_))
    P = sp.Poly(sh, _t)
    PIECES.append((float(lo_), float(hi_), [float(c) for c in P.all_coeffs()],
                   [float(c) for c in sp.Poly(sp.diff(sh, _t), _t).all_coeffs()]))
A_COEF = float(sp.Poly(SYM_PIECES[0][2], _q).LC())  # f'' = A q^4 on [0, 1/2]
GLX, GLW = np.polynomial.legendre.leggauss(10)


def fpp(Q):
    """f''(Q) for the blend (Q >= 0)."""
    Q = np.asarray(Q, float); out = np.where(Q >= 1.0, 1.0, 0.0)
    for lo, hi, cf, _ in PIECES:
        m = (Q > lo) & (Q <= hi) if lo > 0 else (Q >= 0) & (Q <= hi)
        out = np.where(m, np.polyval(cf, np.clip(Q, lo, hi) - lo), out)
    return out


def fppp(Q):
    Q = np.asarray(Q, float); out = np.zeros_like(Q)
    for lo, hi, _, cf in PIECES:
        m = (Q > lo) & (Q <= hi) if lo > 0 else (Q >= 0) & (Q <= hi)
        out = np.where(m, np.polyval(cf, np.clip(Q, lo, hi) - lo), out)
    return out


def _gint(a, b):
    """int_a^b sqrt(f''(q) / q) dq by 10-point Gauss-Legendre (a, b arrays, inside [1/2, 1])."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    mid, half = 0.5 * (a + b), 0.5 * (b - a)
    s = 0.0
    for x, w in zip(GLX, GLW):
        q = mid + half * x
        s = s + w * np.sqrt(np.maximum(fpp(q), 0.0) / q)
    return s * half


QT = np.linspace(0.5, 1.0, 20001)
G_HALF = 0.4 * np.sqrt(A_COEF) * 0.5 ** 2.5
GT = G_HALF + np.concatenate([[0.0], np.cumsum(_gint(QT[:-1], QT[1:]))])
G_ONE = float(GT[-1])


def G(Q):
    Q = np.asarray(Q, float); out = np.empty_like(Q)
    lo = Q <= 0.5; hi = Q >= 1.0; mid = ~(lo | hi)
    out[lo] = 0.4 * np.sqrt(A_COEF) * np.maximum(Q[lo], 0.0) ** 2.5
    out[hi] = G_ONE + 2.0 * (np.sqrt(Q[hi]) - 1.0)
    if np.any(mid):
        Qm = Q[mid]; k = np.clip(np.searchsorted(QT, Qm) - 1, 0, len(QT) - 2)
        out[mid] = GT[k] + _gint(QT[k], Qm)
    return out


def Ginv(g):
    g = np.asarray(g, float); out = np.empty_like(g)
    lo = g <= G_HALF; hi = g >= G_ONE; mid = ~(lo | hi)
    out[lo] = (np.maximum(g[lo], 0.0) / (0.4 * np.sqrt(A_COEF))) ** 0.4
    out[hi] = ((g[hi] - G_ONE) / 2.0 + 1.0) ** 2
    if np.any(mid):
        gm = g[mid]; Q = np.interp(gm, GT, QT)
        for _ in range(4):
            Q = np.clip(Q - (G(Q) - gm) / np.sqrt(fpp(Q) / Q), 0.5, 1.0)
        out[mid] = Q
    return out


class EOS:
    """kind: 'form' (h = b f'(Pi/b)), 'm6' (h = Pi^5), 'burgers' (h = Pi^2), 'gamma2' (h = Pi)."""

    def __init__(self, kind, b=0.0):
        self.kind, self.b = kind, b

    def c(self, P):
        P = np.maximum(np.asarray(P, float), 0.0)
        k = self.kind
        if k == "m6": return np.sqrt(5.0) * P ** 2.5
        if k == "burgers": return np.sqrt(2.0) * P
        if k == "gamma2": return np.sqrt(P)
        if k == "form": return np.sqrt(P * fpp(P / self.b))
        raise ValueError(k)

    def phi(self, P):
        P = np.maximum(np.asarray(P, float), 0.0)
        k = self.kind
        if k == "m6": return 2.0 / np.sqrt(5.0) * P ** 2.5
        if k == "burgers": return np.sqrt(2.0) * P
        if k == "gamma2": return 2.0 * np.sqrt(P)
        if k == "form": return np.sqrt(self.b) * G(P / self.b)
        raise ValueError(k)

    def phiinv(self, f):
        f = np.asarray(f, float)
        k = self.kind
        if k == "m6": return (np.maximum(f, 0.0) * np.sqrt(5.0) / 2.0) ** 0.4
        if k == "burgers": return f / np.sqrt(2.0)
        if k == "gamma2": return (np.maximum(f, 0.0) / 2.0) ** 2
        if k == "form": return self.b * Ginv(np.maximum(f, 0.0) / np.sqrt(self.b))
        raise ValueError(k)

    def dlnc_dlnP(self, P):
        P = np.asarray(P, float)
        k = self.kind
        if k == "m6": return np.full_like(P, 2.5)
        if k == "burgers": return np.ones_like(P)
        if k == "gamma2": return np.full_like(P, 0.5)
        Q = P / self.b
        return 0.5 + 0.5 * Q * fppp(Q) / fpp(Q)
