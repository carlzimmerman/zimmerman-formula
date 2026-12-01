#!/usr/bin/env python3
"""L3K1: the static interpolation of Neon's L3-norm khronon (CRITERIA.md section 0), and the twins' functions.
x = |grad Phi| / a0 (total field), y = g_N / a0.  w = (1 + sqrt(1 + 4 x^3)) / 2 solves w^2 - w - x^3 = 0;
mu = x / w^(2/3), equivalently mu^3 = x^3 / (x^3 + w) (Lean, L3K1.lean); AQUAL: mu(x) x = y.
Twin T1 (Neon's monomial, normalised so mu -> 1): s^3 - s^2 = x^3, mu = x / s.  Simple-mu (the law): mu = x / (1 + x).
numpy only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import numpy as np

def _x(x): return np.maximum(np.asarray(x, float), 1e-300)
def w_of(x):
    x = _x(x); return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * x ** 3))
def mu(x):
    x = _x(x); w = w_of(x); return np.cbrt(x ** 3 / (x ** 3 + w))
def one_minus_mu(x):
    """1 - mu = (1 - mu^3) / (1 + mu + mu^2), 1 - mu^3 = w / (x^3 + w) (stable at large x)."""
    x = _x(x); w = w_of(x); m = np.cbrt(x ** 3 / (x ** 3 + w)); return (w / (x ** 3 + w)) / (1.0 + m + m * m)

# ---- the monomial twin T1
def s_T1(x):
    """largest real root of s^3 - s^2 - x^3 = 0 (s >= 1)."""
    x = _x(x); s = np.maximum(1.0, x + 1.0 / 3.0)
    for _ in range(60):
        f = s ** 3 - s ** 2 - x ** 3; d = 3 * s ** 2 - 2 * s; s = s - f / d
    return s
def mu_T1(x): x = _x(x); return x / s_T1(x)
def one_minus_mu_T1(x):
    x = _x(x); s = s_T1(x); return (s - x) / s
# ---- simple-mu (the law)
def mu_simple(x): x = _x(x); return x / (1.0 + x)
def one_minus_mu_simple(x): x = _x(x); return 1.0 / (1.0 + x)

FUN = {"L3K1": (mu, one_minus_mu), "T1": (mu_T1, one_minus_mu_T1), "simple": (mu_simple, one_minus_mu_simple)}

_LX = np.linspace(-35.0, 35.0, 140001)
_TAB = {}
def _table(name):
    if name not in _TAB:
        m, _ = FUN[name]; x = np.exp(_LX); _TAB[name] = _LX + np.log(m(x))
    return _TAB[name]
def x_of_y(y, name="L3K1"):
    """total x from Newtonian y: solve x mu(x) = y (monotone); table + Newton polish in ln x."""
    m, _ = FUN[name]; y = _x(y); ly = np.log(y); ly_tab = _table(name)
    lx = np.interp(ly, ly_tab, _LX)
    for _ in range(4):
        h = 1e-6
        f0 = lx + np.log(m(np.exp(lx))) - ly
        f1 = (lx + h) + np.log(m(np.exp(lx + h))) - ly
        lx = lx - f0 * h / (f1 - f0)
    return np.exp(lx)
def nu_minus_1(y, name="L3K1"):
    """g/g_N - 1 = 1/mu - 1 = (1 - mu)/mu at x = x(y) (stable)."""
    m, omm = FUN[name]; x = x_of_y(y, name); return omm(x) / m(x)
def g_of_gN(gN, a0, name="L3K1"):
    return a0 * x_of_y(np.asarray(gN, float) / a0, name)
