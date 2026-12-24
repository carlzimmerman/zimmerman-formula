"""CIG1 blind second program, part 1: ordinary matter and its bent light under g^2/(a0+g) = g_N (or McGaugh's curve), written from the frozen page alone.
Ordinary matter is a point (or a point plus hot gas spread as 1/r^2 to 100 kpc). The extra mass is cut at rcut. Units kpc, Msun, km/s; output Msun/pc^2.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.interpolate import CubicSpline
G = 4.30091e-6                              # kpc (km/s)^2 / Msun
A0U = 3.0857e19 / 1e6                       # m/s^2 -> (km/s)^2 / kpc
MARKS = {"canonical": 9.3603e-11, "alt": 1.1312e-10, "SPARC": 1.20e-10}
ED = np.array([60., 75, 95, 120, 150, 190, 240, 300])       # the seven counted rings
NR = 7
RGAS = 100.


def cold_gas(M):                            # blue
    X = 0.75 - 38.2 * (M / 1.5e24) ** 0.22
    return M * (11550 * M ** -0.46 + 0.07) / X


def hot_gas(M):                             # red
    return M * 10 ** -5.414 * M ** 0.47


def nu(y, curve):
    """g/g_N and its slope, y = g_N/a0"""
    if curve == "simple":
        s = np.sqrt(.25 + 1 / y)
        return .5 + s, -1 / (2 * y * y * s)
    e = np.exp(-np.sqrt(y)); d = -np.expm1(-np.sqrt(y))
    return 1 / d, -e / (2 * np.sqrt(y) * d * d)


_x, _w = np.polynomial.legendre.leggauss(48)


def _seg(R, a, b, Mp, Mg, a0, curve):
    """shells a < r < b (both >= R) of the extra mass: the part of them inside the cylinder R, and their surface density at R"""
    ua, ub = np.arccosh(np.maximum(a / R, 1)), np.arccosh(np.maximum(b / R, 1))
    u = ua[..., None] + (ub - ua)[..., None] * (_x + 1) / 2; w = (ub - ua)[..., None] * _w / 2
    r = R[..., None] * np.cosh(u)
    B = Mp[..., None] + Mg[..., None] * np.minimum(r / RGAS, 1); dB = np.where(r < RGAS, Mg[..., None] / RGAS, 0.)
    y = G * B / (r * r * a0[..., None]); n, dn = nu(y, curve)
    m1 = dB * (n - 1) + B * dn * y * (dB / B - 2 / r)                                            # slope of the extra mass
    return (w * m1 * R[..., None] * np.sinh(u) * (1 - np.tanh(u))).sum(-1), (w * m1 / r).sum(-1) / (2 * np.pi)


def excess(R, Mp, Mg, a0, rcut, curve="simple"):
    """excess surface density at radii R (all broadcast); Mp point mass, Mg hot gas spread to 100 kpc; a0 in (km/s)^2/kpc"""
    R, Mp, Mg, a0 = [np.array(v) for v in np.broadcast_arrays(*(np.asarray(v, float) for v in (R, Mp, Mg, a0)))]
    B = Mp + Mg * np.minimum(R / RGAS, 1); cyl = B * nu(G * B / (R * R * a0), curve)[0]; S = np.zeros(R.shape)      # all mass inside the sphere R
    rc = np.full(R.shape, float(rcut)); gas = np.any(Mg > 0); mid = np.clip(np.full(R.shape, RGAS), R, rc)
    for a, b in (((R, mid), (mid, rc)) if gas else ((R, rc),)):
        c, s = _seg(R, a, b, Mp, Mg, a0, curve); cyl = cyl + c; S = S + s
    if gas:                                 # the gas itself: density Mg / (4 pi 100 r^2) inside 100 kpc
        t = np.sqrt(np.maximum(RGAS ** 2 - R * R, 0)); th = np.arctan2(t, R); q = np.minimum(R, RGAS) / RGAS
        S = S + Mg / (2 * np.pi * RGAS * R) * th
        cyl = cyl + Mg * np.where(R < RGAS, (1 - q) - (np.sqrt(np.maximum(1 - q * q, 0)) - q * th), 0.)
    return (cyl / (np.pi * R * R) - S) / 1e6


_rx, _rw = np.polynomial.legendre.leggauss(8)
RN = np.sqrt(ED[:-1, None] ** 2 + (ED[1:, None] ** 2 - ED[:-1, None] ** 2) * (_rx + 1) / 2)     # nodes even in area


def ring_excess(Mp, Mg, a0, rcut, curve="simple"):
    """area mean over each ring; Mp, Mg, a0 of one shape -> that shape + (7,)"""
    Mp, Mg, a0 = np.broadcast_arrays(*(np.asarray(v, float) for v in (Mp, Mg, a0))); s = (..., None, None)
    return (excess(RN, Mp[s], Mg[s], a0[s], rcut, curve) * _rw / 2).sum(-1)


class Recipe:
    """star mass -> light per ring, tabled in log star mass and log a0 (m/s^2). gas: point, none, spread (red only); colour: blue (cold gas) or red (hot gas)"""
    LM = np.arange(8.4, 13.601, .1); LA = np.arange(-12.6, -7.999, .1)

    def __init__(s, colour, rcut=1000., curve="simple", gas="point"):
        M = 10 ** s.LM; g = 0 * M if gas == "none" else cold_gas(M) if colour == "blue" else hot_gas(M); sp = gas == "spread" and colour == "red"
        s.T = np.log(np.stack([ring_excess(M if sp else M + g, g if sp else 0 * g, np.full(len(M), 10 ** a * A0U), rcut, curve) for a in s.LA]))      # [a0, mass, ring]
        s.c = [CubicSpline(s.LM, t, axis=0) for t in s.T]

    def node(s, lm, i): return np.exp(s.c[i](lm))          # at the i-th a0 of the table, every lens

    def at(s, lm, la): return np.exp(CubicSpline(s.LM, CubicSpline(s.LA, s.T, axis=0)(la), axis=0)(lm))
