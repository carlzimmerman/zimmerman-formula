#!/usr/bin/env python3
"""KLP1: ARA5's pipeline route for the wide-binary gamma_v (the route ARA7's kernel-only rows use), copied so that this lane
never imports ara5.py (whose module reads the DR4 release catalogue at import).

Copied verbatim from closure_2026_12_03/ARA5_dr4_shape_test/ara5.py @ 3c78a1c9e7: legendre, Solver (CW1's QUMOND multipole
solver), make_population_x, vt_custom, the realisation set (rng seed 20261216, master 1,000,000, N_data 30,000, 4 realisations),
fit, pipe_gamma. The frozen pipeline prep_2026/gaia_dr4_prep/wide_binary_pipeline.py is imported read-only.
The realisation set is cached in klp1_pipe_cache.pkl (derived, regenerated if absent; not committed).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import contextlib
import io
import math
import os
import pickle
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PIPE = os.path.join(REPO, "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py")
sys.path.insert(0, os.path.dirname(PIPE)); import wide_binary_pipeline as wbp; sys.path.pop(0)   # noqa: E402 read-only
A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
GEXT = wbp.GEXT_PHYS
FOOT = ("canonical", "alt")
CACHE = os.path.join(HERE, "klp1_pipe_cache.pkl")


# ---------------------------------------------------------------- CW1's solver (verbatim from ara5.py)
def legendre(L, mu):
    Pl = np.zeros((L + 1, mu.size)); dP = np.zeros((L + 1, mu.size)); Pl[0] = 1; dP[0] = 0
    if L >= 1: Pl[1] = mu; dP[1] = 1
    for l in range(1, L):
        Pl[l + 1] = ((2 * l + 1) * mu * Pl[l] - l * Pl[l - 1]) / (l + 1); dP[l + 1] = dP[l - 1] + (2 * l + 1) * Pl[l]
    return Pl, dP


class Solver:
    def __init__(s, eta, nu, L=64, nmu=96, per_dec=200, xmin=1e-7, xmax=1e5):
        s.eta, s.L = eta, L
        s.u = np.linspace(math.log(xmin), math.log(xmax), int(round(per_dec * math.log10(xmax / xmin))) + 1); s.du = s.u[1] - s.u[0]; s.x = np.exp(s.u)
        s.mu, s.w = np.polynomial.legendre.leggauss(nmu); s.st = np.sqrt(1 - s.mu ** 2); s.Pl, s.dP = legendre(L, s.mu)
        X, M = s.x[:, None], s.mu[None, :]; ST = s.st[None, :]
        f = np.ones_like(X * M)
        gfr = -X ** -2.0 * f + eta * M; gft = -eta * ST * np.ones_like(X); gm = np.sqrt(gfr ** 2 + gft ** 2); nue = float(nu(eta)); nf = nu(gm)
        Fr = (nf - 1) * gfr - (nue - 1) * eta * M; Ft = -(nf - nue) * eta * ST * np.ones_like(X)
        l = np.arange(L + 1)[None, :]
        with np.errstate(all="ignore"):
            s.a = (Fr * s.w[None, :]) @ s.Pl.T * (2 * l + 1) / 2
            bb = (Ft * s.w[None, :] * (-ST)) @ s.dP.T
        s.b = np.zeros_like(s.a); s.b[:, 1:] = bb[:, 1:] * (2 * l[:, 1:] + 1) / (2 * l[:, 1:] * (l[:, 1:] + 1))
        assert np.all(np.isfinite(s.a)) and np.all(np.isfinite(s.b)), "non-finite multipole coefficients"
        c = s.a + (l + 1) * s.b; d = s.a - l * s.b; n = s.x.size; lv = np.arange(L + 1)
        A = np.zeros_like(c); B = np.zeros_like(d); q = math.exp(-s.du); qa = q ** (lv + 2); qb = q ** (lv - 1.0)
        A[0] = c[0] / (lv + 2)
        for i in range(n - 1): A[i + 1] = qa * A[i] + 0.5 * s.du * (qa * c[i] + c[i + 1])
        B[-1] = d[-1] / (lv + 1)
        for i in range(n - 2, -1, -1): B[i] = qb * B[i + 1] + 0.5 * s.du * (d[i] + qb * d[i + 1])
        s.gr = s.a - (lv * (lv + 1) / (2 * lv + 1))[None, :] * (A + B)
        s.gself = float(s.gr[0, 1]) if L >= 1 else 0.0
        s.spl = CubicSpline(s.u, s.gr * s.x[:, None] ** 2, axis=0); s.spl0 = CubicSpline(s.u, s.a[:, 0] * s.x ** 2)

    def gamma_avg(s, x):
        x = np.asarray(x, float); return 1 - s.spl0(np.log(np.clip(x, s.x[0], s.x[-1])))

    def mono(s, x):
        return float(np.interp(math.log(x), s.u, s.gr[:, 0]))

    def q2_route2(s, x):
        return 1.5 * abs(float(np.interp(math.log(x), s.u, s.gr[:, 2]))) / x


# ---------------------------------------------------------------- pipeline mirror (verbatim from ara5.py)
def make_population_x(N, rng, dr4=True, dmax_pc=250., smin_kAU=2., smax_kAU=30., Gcut=17., ecc='thermal'):
    G, MSUN, KAU = wbp.G, wbp.MSUN, wbp.KAU
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25.**3, dmax_pc**3, N))**(1 / 3.)
    p = -0.6
    lo, hi = (smin_kAU * 0.5)**p, (smax_kAU * 2.0)**p
    a_sma = (rng.uniform(hi, lo, N))**(1 / p) * KAU
    if ecc == 'thermal': e = np.sqrt(rng.uniform(0, 1, N))
    else: e = rng.uniform(0, 1, N)
    Ma = rng.uniform(0, 2 * np.pi, N); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n = np.sqrt(G * Mt * MSUN / a_sma**3)
    b_ = a_sma * np.sqrt(1 - e**2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N); si = np.sqrt(1 - ci**2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    r3d = np.linalg.norm(r3, axis=0)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = G * Mt * MSUN / r3d**2
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.)
    G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, dr4)**2 + wbp.sigma_pm(G2, dr4)**2)
    splx = 1 / np.sqrt(wbp.sigma_plx(G1, dr4)**-2 + wbp.sigma_plx(G2, dr4)**-2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > smin_kAU * KAU) & (s_obs < smax_kAU * KAU) & (d < dmax_pc)
           & (np.maximum(G1, G2) < Gcut) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel], d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel],
                g_true=g_true[sel], g_proj=G * M_obs[sel] * MSUN / s_obs[sel]**2, vc_obs=np.sqrt(G * M_obs[sel] * MSUN / s_obs[sel]),
                M1x=M1[sel] * MSUN, M2x=M2[sel] * MSUN, Mtx=Mt[sel] * MSUN, r3d=r3d[sel])


def vt_custom(pop, gv):
    vX = (gv * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.); vY = (gv * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


# ---------------------------------------------------------------- the realisation set (ara5.py lines 380-386), cached
KEEP = ("pmx", "pmy", "npmx", "npmy", "d_obs", "g_proj", "vc_obs", "Mtx", "r3d")


def setup():
    if os.path.exists(CACHE):
        return pickle.load(open(CACHE, "rb"))
    rng = np.random.default_rng(20261216); pop_m = wbp.make_population(1_000_000, rng, dr4=True)
    with contextlib.redirect_stdout(io.StringIO()):
        MOD = {f: wbp.model_medians(pop_m, A0[f], wbp.GRID, rng) for f in FOOT}
    del pop_m
    ND, NREAL = 30000, 4
    DRAWS = []
    for _ in range(NREAL):
        pp = make_population_x(int(ND * 2.7), rng, dr4=True); keep = rng.permutation(len(pp['s_obs']))[:ND]
        DRAWS.append({k: pp[k][keep] for k in KEEP})
    S = dict(MOD=MOD, DRAWS=DRAWS)
    pickle.dump(S, open(CACHE, "wb"))
    return S


S = setup()
MOD, DRAWS = S["MOD"], S["DRAWS"]


def fit(foot, vt, pop, seed):
    with contextlib.redirect_stdout(io.StringIO()):
        g, sg, med, sgm, cnt = wbp.run_fit(np.log10(pop['g_proj'] / A0[foot]), vt, MOD[foot], np.random.default_rng(seed), "ara5")
    return g, sg


def pipe_gamma(foot, vfun):
    gs = []
    for k, pop in enumerate(DRAWS):
        gs.append(fit(foot, vt_custom(pop, vfun(pop)), pop, 900 + k)[0])
    return float(np.mean(gs)), float(np.std(gs)), gs


# ---------------------------------------------------------------- the engine's route for one kernel (ara7_kernel_only.avg_boost_fun, QUMOND)
def yNe_of(nu, et):
    return brentq(lambda y: y * float(nu(np.array([y]))[0]) - et, 1e-12, et + 1e-9, xtol=1e-15, rtol=1e-14)


def solver_for(nu, foot):
    return Solver(yNe_of(nu, GEXT / A0[foot]), nu)


def gamma_v(nu, foot, solver=None):
    s = solver if solver is not None else solver_for(nu, foot); a0 = A0[foot]
    f = lambda pop: np.sqrt(np.maximum(s.gamma_avg(pop["r3d"] / np.sqrt(wbp.G * pop["Mtx"] / a0)), 0.0))
    return pipe_gamma(foot, f)


def pairs(foot):
    """x = r3d / r_M(M_t) and the deep / anchor masks of the proxy (FROZEN_CRITERIA section 3), pooled over realisations."""
    a0 = A0[foot]
    x = np.concatenate([p["r3d"] / np.sqrt(wbp.G * p["Mtx"] / a0) for p in DRAWS])
    ly = np.concatenate([np.log10(p["g_proj"] / a0) for p in DRAWS])
    deep = (ly >= -1.5) & (ly < 0.5); anc = (ly >= 0.5) & (ly < 2.2)
    return x, deep, anc
