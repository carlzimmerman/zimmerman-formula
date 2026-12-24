#!/usr/bin/env python3
"""CGS1B, blind second program: sample, law, halos, fit. Import only.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True
import numpy as np, warnings; warnings.filterwarnings("ignore", message=".*encountered in matmul")      # false alarms of the Mac vector library
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.special import erf
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(REPO, "_external_data", "cgs1b"); C = 299792.458; AS = np.pi / 180 / 3600; LN = math.log(10)
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); G = 4.30091e-6; KPC = 3.0856775814913673e19; X5 = 5.41
MID = np.poly1d(json.load(open(os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs", "gsh1_width.json")))["mid"]); mid = lambda lb: MID(np.clip(lb, 8.5, 11.5))
def uv(ra, de): ra, de = np.radians(ra), np.radians(de); return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
BASE = dict(snr=6.5, lo=9.7, hi=11.3, cz=(2100., 21000.), rin=30., rout=300., win=1000., sep=3., disc=1.2, lone=500., lonedv=1000., margin=0.5, tel=None, optical=False)
_T = {}
def tables():
    if not _T:
        _T["Z"] = dict(np.load(os.path.join(OUT, "cat.npz"))); _T["H"] = dict(np.load(os.path.join(OUT, "hosts.npz"))); _T["t"] = cKDTree(_T["Z"]["u"])
    return _T["H"], _T["Z"], _T["t"]
def hosts(say=None, **kw):
    """lone hosts: one per atlas galaxy, FASHI before ALFALFA, best signal first; place from the atlas; redshift optical where the merged list has one at that place"""
    q = dict(BASE, **kw); H, Z, t = tables(); say = say or (lambda *a: 0)
    k = H["snr"] >= q["snr"]
    if q["tel"] is not None: k &= H["tel"] == q["tel"]
    o = np.flatnonzero(k); o = o[np.lexsort((-H["snr"][o], H["tel"][o], H["row"][o]))]; o = o[np.r_[True, H["row"][o][1:] != H["row"][o][:-1]]]; h = {a: b[o] for a, b in H.items()}
    lgas = h["mhi"] + math.log10(1.33); h["mb"] = np.log10(10 ** h["msS"] + 10 ** lgas); h["x"] = lgas - h["msS"] - mid(h["mb"]); h["lgas"] = lgas; U = uv(h["a_ra"], h["a_dec"]); n = len(o); say(f"one entry per galaxy with S/N {q['snr']}: {n}")
    own = t.query_ball_point(U, 8 * AS); ocz = np.full(n, np.nan); bad = np.zeros(n, bool); src = np.full(n, -1); ent = np.full(n, -1)
    for i, v in enumerate(own):
        if not v: continue
        v = np.array(v); d = np.abs(Z["cz"][v] - h["cz"][i]); j = v[np.argmin(d)]
        if d.min() < 500: ocz[i], src[i], ent[i] = Z["cz"][j], Z["zsrc"][j], j
        else: bad[i] = True
    h["opt"] = np.isfinite(ocz); h["osrc"] = src; h["v"] = np.where(h["opt"], ocz, h["cz"]); h["cen"] = Z["bits"][ent] * (ent >= 0); z = h["v"] / C; h["kpc"] = h["D"] * 1e3 * (1 - .225 * z) / (1 + z); h["U"] = U    # kpc per radian
    k = ~bad & (h["v"] > q["cz"][0]) & (h["v"] < q["cz"][1]) & (h["mb"] >= q["lo"]) & (h["mb"] < q["hi"]) & (h["D"] > 5)
    if q["optical"]: k &= h["opt"]
    say(f"optical redshift {int(h['opt'].sum())}; another galaxy's redshift at that place (left out) {int(bad.sum())}; in the mass and redshift range {int(k.sum())}"); h = {a: b[k] for a, b in h.items()}; n = len(h["mb"])
    lone = np.ones(n, bool); rad = np.maximum(q["lone"], q["rout"]) / h["kpc"]; NB = t.query_ball_point(h["U"], rad); I, J = np.repeat(np.arange(n), [len(v) for v in NB]), np.concatenate([np.array(v, int) for v in NB]); d = np.linalg.norm(Z["u"][J] - h["U"][I], axis=1); dv = Z["cz"][J] - h["v"][I]; R = d * h["kpc"][I]; am = d / AS / 60; out = am * 60 > np.maximum(12., q["disc"] * .5 * np.nan_to_num(h["a_d26"][I]) * 60)
    sp = out & (np.abs(dv) < q["lonedv"]) & (R < q["lone"]) & (Z["lm"][J] > h["mb"][I] - q["margin"]); lone[I[sp]] = False; say(f"lone hosts {int(lone.sum())}")
    k = lone[I] & out & (np.abs(dv) < q["win"]) & (R >= q["rin"]) & (R < q["rout"]) & (am > q["sep"]); I, J, dv, R, am = I[k], J[k], dv[k], R[k], am[k]; new = np.cumsum(lone) - 1; h = {a: b[lone] for a, b in h.items()}; c = dict(h=new[I], j=J, dv=dv, R=R, am=am, lm=Z["lm"][J], bits=Z["bits"][J])
    say(f"companions {len(I)} round {len(np.unique(I))} hosts; within 400 km/s {int((np.abs(dv) < 400).sum())}"); return h, c
# ---------------------------------------------------------------- speeds the models give
RG = np.geomspace(1., 1000., 400); RP = np.geomspace(25., 420., 40)
def los(g, slope=2.2, rmax=1000.):
    """line of sight speed (km/s) at RP kpc for pulls g[..., RG] in (km/s)^2/kpc, orbits alike in all directions, companions r^-slope out to rmax"""
    r = RG; n = r ** -slope; f = n * g; lr = np.log(r); y = f * r; inc = .5 * (y[..., 1:] + y[..., :-1]) * np.diff(lr); tot = np.concatenate([np.cumsum(inc[..., ::-1], -1)[..., ::-1], np.zeros(g.shape[:-1] + (1,))], -1); p = tot    # n sigma^2
    o = np.empty(g.shape[:-1] + (len(RP),)); u = np.linspace(0, 1, 200)[1:]
    for i, R in enumerate(RP):
        L = math.sqrt(rmax ** 2 - R ** 2); l = L * u ** 2; w = 2 * L * u; rr = np.sqrt(R * R + l * l); x = np.clip((np.log(rr) - lr[0]) / (lr[1] - lr[0]), 0, len(lr) - 1.0001); a = x.astype(int); b = x - a; P = p[..., a] * (1 - b) + p[..., a + 1] * b; N = rr ** -slope
        o[..., i] = np.sqrt((P * w).sum(-1) / (N * w).sum())
    return o
def law_g(M, a0):
    gn = G * M / RG ** 2; A = a0 * KPC / 1e6; return gn / 2 + np.sqrt(gn * gn / 4 + A * gn)
mn = lambda x: np.log1p(x) - x / (1 + x)
def halo_g(Mb, M200, TAB=None, dc=0.):
    rc = 3 * .07 ** 2 / (8 * math.pi * G); Rv = (3 * M200 / (800 * math.pi * rc)) ** (1 / 3); c = 10 ** (.905 - .101 * np.log10(M200 * .7 / 1e12) + dc); return G * (Mb + X5 / (1 + X5) * M200 * mn(np.minimum(RG, 1e9) * c / Rv) / mn(c)) / RG ** 2
_G = {}
LB = np.arange(8.0, 12.51, .05)
def law_s(lb, R, foot):
    """the law's own spread for ordinary mass 10^lb at R kpc across"""
    if foot not in _G: _G[foot] = np.log10(los(np.array([law_g(10 ** l, A0[foot]) for l in LB])))
    return 10 ** bil(_G[foot], (np.asarray(lb) - LB[0]) / .05, R)
def bil(T, x, R):
    x = np.clip(x, 0, T.shape[0] - 1.0001); i = x.astype(int); f = x - i; lr = np.log(RP); y = np.clip((np.log(R) - lr[0]) / (lr[1] - lr[0]), 0, len(lr) - 1.0001); j = y.astype(int); e = y - j; return (1 - f) * ((1 - e) * T[i, j] + e * T[i, j + 1]) + f * ((1 - e) * T[i + 1, j] + e * T[i + 1, j + 1])
LH = np.arange(9.5, 14.51, .05)
def halo_s(lb, lh, R):
    """the ordinary halo's spread: point of 10^lb and a halo of M200 = 10^lh; speeds squared add"""
    if "h" not in _G: _G["h"] = 2 * np.log10(los(np.array([halo_g(0., 10 ** l) for l in LH]))); _G["p"] = los((G * 1e10 / RG ** 2)[None])[0]
    lr = np.log(RP); P = np.interp(np.log(R), lr, _G["p"]); return np.sqrt(P ** 2 * 10 ** (np.asarray(lb) - 10) + 10 ** bil(_G["h"], (np.asarray(lh) - LH[0]) / .05, R))
# ---------------------------------------------------------------- the fit
def cells(R, mb, x, lo=9.7, hi=11.3, rings=(80., 150.), cuts=(-.15, .15), ringonly=False):
    r = np.digitize(R, rings)
    if ringonly: return r
    nm = int(round((hi - lo) / .4)); m = np.clip(((mb - lo) / .4).astype(int), 0, nm - 1); return r + 3 * (m + nm * np.digitize(x, cuts))
class Fit:
    """truncated Gaussian of width s0 10^(a_m + b x) with err added, over a flat floor with its own share in every cell. par: a (one per mass step, or level and slope), extra slopes, floor shares through a logit"""
    def __init__(s, dv, s0, x, mb, cell, win=1000., err=25., wt=None, steps=.2, lo=9.7, linear=False, more=None):
        s.dv2 = dv ** 2; s.s02 = s0 ** 2; s.win = win; s.e2 = err ** 2; s.w = np.ones(len(dv)) if wt is None else wt
        if linear: X = [np.ones(len(dv)), mb - 10.5]
        else: m = ((mb - lo) / steps + 1e-9).astype(int); X = [(m == k) * 1. for k in np.unique(m)]
        s.nb = len(X); X = X + [x] + (list(more) if more else []); s.X = np.array(X).T; s.c = cell; s.nc = 3 if cell.max() < 3 else 36; s.p = s.A = None
    def f(s, p, w):
        q = s.X.shape[1]; lg = np.clip(s.X @ p[:q], -1.5, 1.5); S2 = s.s02 * 10 ** (2 * lg); V = S2 + s.e2; sg = np.sqrt(V); t = s.win / (math.sqrt(2) * sg); Zn = erf(t); N = np.exp(-.5 * s.dv2 / V) / (math.sqrt(2 * math.pi) * sg) / Zn; fl = 1 / (1 + np.exp(-p[q:])); F = fl[s.c]; U = 1 / (2 * s.win); L = (1 - F) * N + F * U
        dlnN = .5 * s.dv2 / V ** 2 - .5 / V + (2 / math.sqrt(math.pi)) * np.exp(-t * t) * t * .5 / V / Zn; dl = (1 - F) * N / L * dlnN * S2 * 2 * LN * w; gc = (U - N) / L * F * (1 - F) * w; pr = .02 * (p[q:] + 1.) ; return -(w * np.log(L)).sum() + .5 * (pr * (p[q:] + 1.)).sum(), np.r_[-(dl @ s.X), -np.bincount(s.c, gc, s.nc) + pr]
    def run(s, w=None, tol=1e-3):
        """greatest likelihood; steps taken in the plane where the fit's own errors are round, so a dozen are enough"""
        w = s.w if w is None else w * s.w; q = s.X.shape[1]
        if s.p is None: s.p = np.r_[np.zeros(q), np.full(s.nc, -1.)]
        if s.A is None:
            for _ in range(4): s.A = np.linalg.cholesky(s.hess(s.p, s.w)); r = s.walk(s.p, s.w, 1e-4); s.p = r
            s.A = np.linalg.cholesky(s.hess(s.p, s.w))
        return s.walk(s.p, w, tol)
    def walk(s, p0, w, tol):
        g = lambda u: (lambda F, D: (F, D @ s.A))(*s.f(p0 + s.A @ u, w)); r = minimize(g, np.zeros(len(p0)), jac=True, method="L-BFGS-B", options=dict(maxiter=200, ftol=1e-13, gtol=tol)); s.last = r; return p0 + s.A @ r.x
    def like(s, o): s.p, s.A = o.p, o.A; return s
    def hess(s, p, w=None, h=1e-4):
        w = s.w if w is None else w; n = len(p); H = np.empty((n, n))
        for i in range(n): a, b = p.copy(), p.copy(); a[i] += h; b[i] -= h; H[i] = (s.f(a, w)[1] - s.f(b, w)[1]) / (2 * h)
        e, V = np.linalg.eigh(.5 * (H + H.T)); return (V / np.maximum(e, .02)) @ V.T
def setup(h, c, foot, win=1000., err=25., ringonly=False, linear=False, perhost=False, dist=False, lo=9.7, hi=11.3, dv=None, steps=.2, s0=None, sel=None):
    i, R, d = c["h"], c["R"], c["dv"] if dv is None else dv
    if sel is not None: i, R, d = i[sel], R[sel], d[sel]
    mb, x = h["mb"][i], h["x"][i]; s0 = law_s(mb, R, foot) if s0 is None else s0; wt = None
    if perhost: n = np.bincount(i, minlength=len(h["mb"])); wt = 1. / n[i]
    F = Fit(d, s0, x, mb, cells(R, mb, x, lo, hi, ringonly=ringonly), win, err, wt, steps=steps, lo=lo, linear=linear, more=[np.log10(R / 100.)] if dist else None); F.i = i; F.ib = F.nb; F.R = R; return F
def inner(h, i, R, y, steps=.2, lo=9.7, w=None):
    """slope of y on x inside the mass steps"""
    m = ((h["mb"][i] - lo) / steps + 1e-9).astype(int); X = np.array([(m == k) * 1. for k in np.unique(m)] + [h["x"][i]]).T; w = np.ones(len(y)) if w is None else w; return float(np.linalg.solve((X.T * w) @ X, (X.T * w) @ y)[-1])
