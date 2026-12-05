#!/usr/bin/env python3
"""DR4RW1 RUWE model for DR4 single stars, blends and (optionally) a caller's companion excess. numpy only.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing. Calibrated on DR4 itself (FIELD-ISO and CHANCE fit halves; FROZEN_CRITERIA.md sections 2, 3, 5); blind to
pair velocities by construction.

Drop-in for the record's proxy:
    old:  ruwe = sqrt(mod.ruwe0(Gb, zr) ** 2 + exc)                       (the record's DR4TR1 core line 118, DR4TD1 library line 105)
    new:  ruwe = rw1_model.ruwe0(Gb, zr, colour, beta)                    (Gaussian core; colour / beta optional)
          ruwe = sqrt(ruwe ** 2 + exc)                                    (the caller's companion excess, unchanged)
          ruwe = np.fmax(ruwe, rw1_model.blend_draw(theta_partner, G_partner - Gb, Gb, rng))   (the partner's blend)
          missing / ipd: rw1_model.p_missing(...), rw1_model.p_ipd(...)  (or sample_star, which does all of it)
Call with the visible star's G, bp_rp (NaN allowed), |ecliptic latitude| in deg (None = pooled), the partner's angle in
arcsec and dG = G_partner - G_star. nobs is accepted and ignored (not on disk for the calibration).
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TGRID = np.array([1.0127, 1.0386, 1.10, 1.15, 1.25, 1.4, 2.0, 3.0])
G_EDGES = np.concatenate([[-np.inf], np.arange(6.0, 17.0 + 1e-9, 0.5)])   # bin k: [G_EDGES[k], G_EDGES[k+1]); last open
C_EDGES = np.array([0.8, 1.2, 1.8, 2.5])                                   # 5 bins + missing colour (index 5)
B_EDGES = np.array([30.0, 50.0])                                           # |beta| bins
TH_EDGES = np.array([0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0, 30.0])
DG_EDGES = np.array([-2.0, 0.0, 2.0, 4.0])
GC_EDGE = 13.0
NG, NC, NB = len(G_EDGES) - 1, 6, 3
NTH, NDG, NGC = len(TH_EDGES) - 1, 5, 2
QLEV = np.concatenate([[0.0], np.linspace(0.005, 0.995, 99), [1.0]])

_T = {}


def tables(path=None):
    if path is not None or not _T:
        z = np.load(path or os.path.join(HERE, "rw1_tables.npz"))
        _T.clear()
        _T.update({k: z[k] for k in z.files})
    return _T


def gbin(G):
    return np.clip(np.searchsorted(G_EDGES, np.asarray(G, float), "right") - 1, 0, NG - 1)


def cbin(col):
    col = np.asarray(col, float)
    return np.where(np.isfinite(col), np.searchsorted(C_EDGES, np.nan_to_num(col), "right"), 5)


def bbin(beta):
    return np.searchsorted(B_EDGES, np.abs(np.asarray(beta, float)), "right")


def _lookup(name, G, colour=None, beta=None):
    T = tables()
    g = gbin(G)
    if colour is None:
        return T["L1_" + name][g]
    c = cbin(np.broadcast_to(colour, np.shape(g)))
    if beta is None:
        return T["L2_" + name][g, c]
    b = bbin(np.broadcast_to(beta, np.shape(g)))
    return T["L3_" + name][g, c, b]


def ruwe_core(G, colour=None, nobs=None, beta=None):
    """(centre, width) of the single-star core (half-sample mode; lower-half width)."""
    return _lookup("c", G, colour, beta), _lookup("w", G, colour, beta)


def ruwe0(Gm, z, colour=None, beta=None):
    """drop-in for the record's mod.ruwe0(Gm, z): Gaussian core value for standard-normal z."""
    c, w = ruwe_core(Gm, colour, None, beta)
    return c + w * np.asarray(z, float)


def p_single(G, colour=None, beta=None):
    """isolated probabilities: P(RUWE >= t) on TGRID (finite RUWE), missing share, P(ipd > 0), P(ipd > 2)."""
    return dict(P=_lookup("P", G, colour, beta), miss=_lookup("miss", G, colour, beta), i0=_lookup("i0", G, colour, beta),
                i2=_lookup("i2", G, colour, beta), fcore=_lookup("fcore", G, colour, beta))


def p_core(G, colour=None, beta=None):
    """P(RUWE >= t) on TGRID for the Gaussian core alone."""
    from math import erf, sqrt
    c, w = ruwe_core(G, colour, None, beta)
    x = (TGRID[None, :] - np.atleast_1d(c)[:, None]) / np.atleast_1d(w)[:, None]
    phi = 0.5 * (1 + np.vectorize(lambda v: erf(v / sqrt(2)))(x))
    return 1 - phi


def sample_single(G, colour, beta, rng, tail=True, with_missing=True):
    """single unblended star: RUWE draw (NaN = missing, drawn at the isolated missing share)."""
    G = np.atleast_1d(np.asarray(G, float))
    n = len(G)
    if tail:
        Q = _lookup("q", G, colour, beta)
        u = rng.random(n)
        k = np.clip(np.searchsorted(QLEV, u, "right") - 1, 0, len(QLEV) - 2)
        f = (u - QLEV[k]) / (QLEV[k + 1] - QLEV[k])
        r = Q[np.arange(n), k] * (1 - f) + Q[np.arange(n), k + 1] * f
    else:
        c, w = ruwe_core(G, colour, None, beta)
        r = c + w * rng.standard_normal(n)
    if not with_missing:
        return r
    miss = rng.random(n) < _lookup("miss", G, colour, beta)
    return np.where(miss, np.nan, r)


def _bcells(theta, dG, G):
    theta = np.atleast_1d(np.asarray(theta, float))
    t = np.clip(np.searchsorted(TH_EDGES, theta, "right") - 1, 0, NTH - 1)
    far = ~(theta < TH_EDGES[-1])                       # >= 30 arcsec, inf or NaN: no blend
    d = np.searchsorted(DG_EDGES, np.nan_to_num(np.atleast_1d(np.asarray(dG, float)), nan=99.0), "right")
    g = (np.atleast_1d(np.asarray(G, float)) >= GC_EDGE).astype(int)
    return t, d, g, far


def blend(theta, dG, G):
    """blend excesses (clipped, non-increasing in t): E on TGRID, M (missing), I0 (ipd > 0), I2 (ipd > 2); zero beyond 30"."""
    T = tables()
    t, d, g, far = _bcells(theta, dG, G)
    out = {}
    for k in ("E", "M", "I0", "I2"):
        v = T["B_" + k + "_model"][t, d, g]
        out[k] = np.where(far[:, None] if v.ndim == 2 else far, 0.0, v)
    return out


def blend_draw(theta, dG, G, rng):
    """rblend with CDF F_b(t) = 1 - E_t (piecewise linear on TGRID); 0 = no effect. RUWE = max(r0, rblend)."""
    E = blend(theta, dG, G)["E"]
    n = len(E)
    u = rng.random(n)
    Fb = 1 - E                                          # non-decreasing in t
    r = np.zeros(n)
    above = u > Fb[:, 0]
    for i in np.flatnonzero(above):
        f = Fb[i]
        if u[i] > f[-1]:
            r[i] = TGRID[-1] * (1 + rng.random())       # beyond the grid: spread over 3-6
        else:
            j = int(np.searchsorted(f, u[i], "left"))
            j = max(j, 1)
            lo, hi = f[j - 1], f[j]
            x = 0.0 if hi <= lo else (u[i] - lo) / (hi - lo)
            r[i] = TGRID[j - 1] + x * (TGRID[j] - TGRID[j - 1])
    return r


def p_missing(G, colour, beta, theta, dG):
    m = _lookup("miss", G, colour, beta)
    return 1 - (1 - m) * (1 - blend(theta, dG, G)["M"])


def p_ipd(G, colour, beta, theta, dG):
    b = blend(theta, dG, G)
    return (1 - (1 - _lookup("i0", G, colour, beta)) * (1 - b["I0"]),
            1 - (1 - _lookup("i2", G, colour, beta)) * (1 - b["I2"]))


def p_star(G, colour, beta, theta, dG, tail=True):
    """analytic P(RUWE >= t) on TGRID (finite RUWE) for a star with a neighbour at theta: 1 - (1 - P_iso)(1 - E)."""
    P = p_single(G, colour, beta)["P"] if tail else p_core(G, colour, beta)
    E = blend(theta, dG, G)["E"]
    return 1 - (1 - P) * (1 - E)


def sample_star(G, colour, beta, theta, dG, rng, tail=True, exc=None):
    """full draw: RUWE (NaN if missing) and ipd category (0: ipd = 0; 1: 0 < ipd <= 2; 2: ipd > 2).
    exc: optional companion excess var / sig_eff^2 from the caller (then the Gaussian core is used: H4 convention)."""
    G = np.atleast_1d(np.asarray(G, float))
    n = len(G)
    if exc is not None:
        r0 = np.sqrt(ruwe0(G, rng.standard_normal(n), colour, beta) ** 2 + np.asarray(exc, float))
    else:
        r0 = sample_single(G, colour, beta, rng, tail=tail, with_missing=False)   # missing drawn below, blend included
    r = np.fmax(r0, blend_draw(theta, dG, G, rng))
    miss = rng.random(n) < p_missing(G, colour, beta, theta, dG)
    p0, p2 = p_ipd(G, colour, beta, theta, dG)
    u = rng.random(n)
    ipd = np.where(u < p2, 2, np.where(u < np.fmax(p0, p2), 1, 0))
    ipd = np.where(miss, 0, ipd)
    return np.where(miss, np.nan, r), ipd
