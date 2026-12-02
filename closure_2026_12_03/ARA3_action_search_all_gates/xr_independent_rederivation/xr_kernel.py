"""Shared kernel for the XR re-derivation, written from the problem statement only.

QUMOND interpolation:  nu(y) = 1 / (1 - exp(-sqrt y)),  g = nu(g_N/a0) g_N.
AQUAL  interpolation:  mu(x) with x mu(x) = y  and  mu = 1/nu(y).
Parametrise by t = sqrt(y) > 0:
    mu = 1 - exp(-t),   y = t^2,   x = y/mu = t^2 / (1 - exp(-t)).
Given x, t solves f(t) = t^2 - x (1 - exp(-t)) = 0 (unique positive root; f convex,
f(min(x, sqrt x)) >= 0, so Newton from t0 = min(x, sqrt x) converges monotonically).
"""
import numpy as np


def t_of_x(x, iters=80):
    """Positive root t of t^2 = x (1 - e^-t), vectorised, real x >= 0."""
    x = np.asarray(x, dtype=float)
    t = np.minimum(x, np.sqrt(x))
    t = np.where(x > 0, t, 0.0)
    for _ in range(iters):
        em = -np.expm1(-t)               # 1 - e^-t
        f = t * t - x * em
        fp = 2 * t - x * np.exp(-t)
        step = np.where(fp > 0, f / np.where(fp > 0, fp, 1.0), 0.0)
        t_new = t - step
        if np.all(np.abs(step) <= 1e-15 * np.maximum(t, 1e-300)):
            t = t_new
            break
        t = t_new
    return t


def mu_of_x(x):
    """AQUAL mu(x) for the kernel; mu -> x for x -> 0, 1 - mu -> e^{-sqrt x} for x -> inf."""
    x = np.asarray(x, dtype=float)
    t = t_of_x(x)
    return -np.expm1(-t)


def one_minus_mu_of_x(x):
    t = t_of_x(np.asarray(x, dtype=float))
    return np.exp(-t)


def dlnmu_dlnx(x):
    """L(x) = d ln mu / d ln x  (in [0, 1])."""
    x = np.asarray(x, dtype=float)
    t = t_of_x(x)
    em = -np.expm1(-t)
    # x(t) = t^2/em ; dx/dt = (2 t em - t^2 e^-t)/em^2 ; dmu/dt = e^-t
    dxdt = (2 * t * em - t * t * np.exp(-t)) / em**2
    dmudx = np.exp(-t) / dxdt
    return dmudx * x / em


def nu_of_y(y):
    y = np.asarray(y, dtype=float)
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def nu_minus_1(y):
    y = np.asarray(y, dtype=float)
    with np.errstate(over="ignore"):          # expm1 -> inf for y > ~5e5 gives the exact limit 0
        return 1.0 / np.expm1(np.sqrt(y))


def dlnnu_dlny(y):
    """d ln nu / d ln y = -(t/2) e^-t/(1-e^-t), t = sqrt y."""
    t = np.sqrt(np.asarray(y, dtype=float))
    return -0.5 * t * np.exp(-t) / (-np.expm1(-t))


def y_of_x(x):
    """Newtonian y for a MOND field x: y = x mu(x) = t^2."""
    t = t_of_x(np.asarray(x, dtype=float))
    return t * t
