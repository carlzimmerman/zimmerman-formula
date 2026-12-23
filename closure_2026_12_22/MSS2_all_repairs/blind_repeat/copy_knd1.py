#!/usr/bin/env python3
"""KND1 blind second program. Stages: prep | controls | headline | rows | extras | all.
Written from FROZEN_CRITERIA.md alone. kappa = 1/2, 5.41 and L* are fitted numbers."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, json, time
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize, least_squares
from scipy.special import erf
from multiprocessing import Pool
import sel as S_

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TMP = os.environ["MSS2_TMP"]
CACHE = os.path.join(TMP, "prep.npz")
OUT, JSN = os.path.join(TMP, "knd1_blind.out"), os.path.join(TMP, "knd1_blind.json")
C = 299792.458
trap = getattr(np, "trapezoid", None) or np.trapz
GN = 6.6743e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RINGS = np.array([30, 75, 130, 200, 300.])
PR = np.array([30, 50, 75, 100, 130, 165, 200, 250, 300, 375, 450.])
VW = 2000.0
NBOOT = 300

def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    with open(OUT, "a") as f: f.write(s + "\n")
def store(key, val):
    d = json.load(open(JSN)) if os.path.exists(JSN) else {}
    d[key] = val
    json.dump(d, open(JSN, "w"), indent=1, default=float)

# ---------------------------------------------------------------- distances
_zg = np.linspace(0, 0.6, 6001)
_e = 1 / np.sqrt(0.3 * (1 + _zg) ** 3 + 0.7)
_dc = np.concatenate([[0], np.cumsum((_e[1:] + _e[:-1]) / 2 * np.diff(_zg))]) * C / 70.0 * 1000
def DA(z): return np.interp(z, _zg, _dc) / (1 + z)      # proper kpc per radian
def uvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def chord(theta): return 2 * np.sin(np.asarray(theta) / 2)

def flat_query(tree, x, r):
    n = tree.query_ball_point(x, r, return_length=True)
    lst = tree.query_ball_point(x, r)
    i = np.repeat(np.arange(len(x)), n)
    j = np.concatenate([np.asarray(l, dtype=int) for l in lst]) if n.sum() else np.zeros(0, int)
    return i, j

def match(u1, z1, u2, z2, sep, dz=0.002):
    """best (nearest) partner of 1 in 2 within sep arcsec and dz; -1 if none"""
    t = cKDTree(u2); d, j = t.query(u1, k=6, distance_upper_bound=chord(np.radians(sep / 3600)))
    ok = np.isfinite(d); jj = np.where(ok, j, 0)
    ok &= np.abs(z2[jj] - z1[:, None]) < dz
    first = np.argmax(ok, axis=1); res = jj[np.arange(len(u1)), first]
    return np.where(ok.any(1), res, -1)

# ---------------------------------------------------------------- prep
def prep():
    from astropy.io import fits
    d = fits.getdata(os.path.join(REPO, "_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits"), 1)
    g = {k: np.asarray(d[k]).astype(float) for k in ["RA", "DEC", "Z", "ABS_MAG_R", "APP_MAG_R", "Z_ASSIGNED_FLAG", "G_R", "LOGMSTAR"]}
    g["LOGMSTAR"] = S_.LM; LMW = S_.LMW; g["ABS_MAG_R"] = S_.ABSR; g["G_R"] = S_.GR   # MSS2
    q = S_.Q
    meas = np.isin(g["Z_ASSIGNED_FLAG"], [0, -1]); u = uvec(g["RA"], g["DEC"])
    cand = np.where(meas & (g["Z"] > 0.02) & (g["Z"] < 0.16) & (g["LOGMSTAR"] >= 10.9) & (g["LOGMSTAR"] <= 11.3) & S_.HOST)[0]
    near = np.where(meas & (g["Z"] < 0.172))[0]; tn = cKDTree(u[near])
    zc = g["Z"][cand]
    i, j = flat_query(tn, u[cand], chord(1000 / DA(zc)))
    k = near[j]; h = cand[i]
    dv = C * (g["Z"][k] - g["Z"][h]) / (1 + g["Z"][h])
    bad = (k != h) & (np.abs(dv) < 1500) & S_.near(k, h)
    lone = np.ones(len(cand), bool); lone[np.unique(i[bad])] = False
    un = np.where(~meas)[0]; tu = cKDTree(u[un])
    i, j = flat_query(tu, u[cand], chord(300 / DA(zc)))
    bad = g["APP_MAG_R"][un[j]] < g["APP_MAG_R"][cand[i]] + 1
    lone[np.unique(i[bad])] = False
    H = cand[lone]
    # pairs
    i, j = flat_query(tn, u[H], chord(450 / DA(g["Z"][H])))
    k = near[j]; h = H[i]
    R = 2 * np.arcsin(np.linalg.norm(u[k] - u[h], axis=1) / 2) * DA(g["Z"][h])
    dv = C * (g["Z"][k] - g["Z"][h]) / (1 + g["Z"][h])
    ok = (k != h) & (R >= 30) & (R < 450) & (np.abs(dv) < VW) & S_.comp(k, h)
    i, k, R, dv = i[ok], k[ok], R[ok], dv[ok]
    o = np.lexsort((R, k)); i, k, R, dv = i[o], k[o], R[o], dv[o]
    keep = np.concatenate([[True], k[1:] != k[:-1]]); npre = len(k)
    i, k, R, dv = i[keep], k[keep], R[keep], dv[keep]
    # Wisconsin
    w = fits.getdata(os.path.join(REPO, "../_external_data/sdss_wisconsin_pca/wisconsin_pca_bc03-26.fits.gz"), 1)
    W = {c: np.asarray(w[c]).astype(float) for c in ["RA", "DEC", "Z", "VDISP_MEDIAN", "VDISP_ERR", "WARNING", "MSTELLAR_MEDIAN"]}
    gd = (W["WARNING"] == 0) & (W["VDISP_MEDIAN"] > 0) & np.isfinite(W["VDISP_MEDIAN"])
    W = {c: v[gd] for c, v in W.items()}; uw = uvec(W["RA"], W["DEC"])
    m = match(u[H], g["Z"][H], uw, W["Z"], 1.5)
    v = np.where(m >= 0, W["VDISP_MEDIAN"][m], np.nan); ve = np.where(m >= 0, W["VDISP_ERR"][m], np.nan); mw = np.where(m >= 0, W["MSTELLAR_MEDIAN"][m], np.nan)
    # MaNGA
    f = fits.open(os.path.join(REPO, "_external_data/lam1_dynpop_2026_11_03/SDSSDR17_MaNGA_JAM_v2.fits"))
    a = f[1].data; am = np.asarray(a["z"]).astype(float); ua = uvec(np.asarray(a["obj_ra"]).astype(float), np.asarray(a["obj_dec"]).astype(float))
    mi = np.where(meas)[0]
    md = match(ua, am, u[mi], g["Z"][mi], 1.5); mv = match(ua, am, uw, W["Z"], 1.5)
    ok = (md >= 0) & (np.asarray(a["Qual"]) >= 1) & (np.asarray(a["Sigma_Re"]) > 0)
    ids = np.asarray(a["mangaid"]).astype(str); _, fi = np.unique(ids, return_index=True)   # repeats once
    un1 = np.zeros(len(ids), bool); un1[fi] = True; ok &= un1
    s = np.where(ok)[0]; dd = mi[md[s]]
    out = dict(mz=am[s], mDA=np.asarray(a["DA"])[s].astype(float), mS=np.log10(np.asarray(a["Sigma_Re"])[s].astype(float)), mQ=np.asarray(a["Qual"])[s].astype(int),
               mM=LMW[dd], mred=S_.QW[dd], mv=np.where(mv[s] >= 0, W["VDISP_MEDIAN"][mv[s]], np.nan), mve=np.where(mv[s] >= 0, W["VDISP_ERR"][mv[s]], np.nan),
               mMW=np.where(mv[s] >= 0, W["MSTELLAR_MEDIAN"][mv[s]], np.nan), mlam=np.asarray(a["Lambda_Re"])[s].astype(float))
    for t in (2, 3, 4, 5):
        out["mt%d" % t] = np.asarray(f[t].data["log_Mt_rhalf"])[s].astype(float); out["rh%d" % t] = np.asarray(f[t].data["rhalf_arcsec"])[s].astype(float)
    np.savez(CACHE, hz=g["Z"][H], hM=g["LOGMSTAR"][H], hred=q[H], hgr=g["G_R"][H], hv=v, hve=ve, hMW=mw,
             pi=i, pR=R, pdv=dv, pq=10 ** (g["LOGMSTAR"][k].clip(6, 13) - g["LOGMSTAR"][H[i]]), **out)
    say("prep: candidates %d, lone hosts %d, pairs to 450 kpc %d (%d before the nearer-host rule)" % (len(cand), len(H), len(k), npre))

# ---------------------------------------------------------------- the law
def law(b, a0): return b / 2 + np.sqrt(b * b / 4 + a0 * b)
_t = np.concatenate([[0], np.logspace(-3, np.log10(300), 260)])     # z / R
RG = np.geomspace(28, 460, 14); LG = np.linspace(9.6, 13.0, 35)
def vh(logM, a0): return (GN * 10 ** logM * MSUN * a0) ** 0.25 / 1e3
def dens(r, p, rb): return (r / rb) ** (-p[0]) * (1 + r / rb) ** (p[0] - p[1])
def sigma_table(p, a0, rb=150.0):
    """projected sigma^2 / V^2, V = (G m a0)^(1/4), isotropic. Uses S sig^2 = 2 int n g z^2/r dz, S = 2 int n dz."""
    r = RG[:, None] * np.sqrt(1 + _t ** 2); z = RG[:, None] * _t
    n = dens(r, p, rb); den = trap(n, z, axis=1)
    b = GN * 10 ** LG[:, None, None] * MSUN / (r * KPC) ** 2
    g = law(b, a0)
    num = trap(n * g * z * z / r * KPC, z[None], axis=2)
    return (num / den).T / (np.sqrt(GN * 10 ** LG * MSUN * a0))[None, :]     # [R, L]
def sigma_table_beta(p, a0, rb, beta):
    """the same for a constant anisotropy: n s_r^2 r^2b = int n g s^2b ds, then along the line of sight"""
    lr = np.linspace(np.log(25), np.log(460 * 400), 900); r = np.exp(lr); n = dens(r, p, rb)
    g = law(GN * 10 ** LG[:, None] * MSUN / (r * KPC) ** 2, a0); f = n * g * r ** (2 * beta + 1) * KPC; d = np.diff(lr)
    I = np.concatenate([np.cumsum(((f[:, 1:] + f[:, :-1]) / 2 * d)[:, ::-1], axis=1)[:, ::-1], np.zeros((len(LG), 1))], axis=1); I += f[:, -1:] / (p[1] - 2 * beta)
    x = RG[:, None] * np.sqrt(1 + _t ** 2); z = RG[:, None] * _t; nx = dens(x, p, rb); den = trap(nx, z, axis=1); o = []
    for k in range(len(LG)):
        q = np.exp(np.interp(np.log(x), lr, np.log(np.maximum(I[k], 1e-300)))) * x ** (-2 * beta) * (1 - beta * RG[:, None] ** 2 / x ** 2)
        o.append(trap(q, z, axis=1) / den)
    return np.array(o).T / (np.sqrt(GN * 10 ** LG * MSUN * a0))[None, :]
def two_body(q): return 2 / 3 * ((1 + q) ** 1.5 - 1 - q ** 1.5) * (1 + q) / q     # deep law, relative pull over that on a test body
def interp2(T, R, L):
    x = np.interp(np.log(R), np.log(RG), np.arange(len(RG))); y = (L - LG[0]) / (LG[1] - LG[0])
    i = np.clip(x.astype(int), 0, len(RG) - 2); j = np.clip(y.astype(int), 0, len(LG) - 2); fx, fy = x - i, y - j
    return (1-fx)*(1-fy)*T[i, j] + fx*(1-fy)*T[i+1, j] + (1-fx)*fy*T[i, j+1] + fx*fy*T[i+1, j+1]
LN = np.linspace(-1.2, 1.6, 29)
def s_curve(T, R, M, om):
    om = om / om.sum()
    # coarse histogram of the pairs in R and M keeps this quick and exact enough
    return np.array([np.sqrt((om * 10 ** (l / 2) * interp2(T, R, l + M)).sum()) for l in LN])
def n_of_s(curve, s): return 10 ** np.interp(np.log(s), np.log(curve), LN)
def dlnN_dlns(curve, s):
    return (np.log(n_of_s(curve, s * 1.02)) - np.log(n_of_s(curve, s / 1.02))) / (2 * np.log(1.02))

# ---------------------------------------------------------------- speed fit
class Fit: pass
def fit_speed(dv, V, dS, ring, col, w, nring, mode="e", start=None):
    """mode: 'e' free, '0' fixed at 0, or a number = fixed. col 1 red, 0 blue. Returns lns[blue, red], e, floors."""
    cell = ring + nring * col; adv2 = dv * dv
    efix = None if mode == "e" else float(mode); W = w / w.sum()
    ln10 = np.log(10)
    def f(t):
        e = t[2] if efix is None else efix
        ls = np.where(col == 1, t[1], t[0]) + e * ln10 * dS
        sg = V * np.exp(ls); u2 = adv2 / sg ** 2
        G = np.exp(-u2 / 2) / (sg * 2.5066282746)
        fl = 1 / (1 + np.exp(-t[3:])); F = fl[cell]
        p = (1 - F) * G + F / (2 * VW)
        d = W * (1 - F) * G / p * (u2 - 1)
        gr = np.empty_like(t); r = col == 1
        gr[0] = d[~r].sum(); gr[1] = d[r].sum(); gr[2] = (d * dS).sum() * ln10 if efix is None else 0
        gr[3:] = np.bincount(cell, W * (1 / (2 * VW) - G) / p * F * (1 - F), minlength=2 * nring)
        return -(W * np.log(p)).sum(), -gr
    t0 = np.r_[np.log(0.65), np.log(0.8), 0.2 if efix is None else 0, np.full(2 * nring, -0.7)] if start is None else start
    r = minimize(f, t0, jac=True, method="L-BFGS-B", bounds=[(-3, 1.5)] * 2 + [(-4, 4)] + [(-7, 7)] * (2 * nring), options=dict(maxiter=400, ftol=1e-12, gtol=1e-8))
    o = Fit(); o.x = r.x; o.e = r.x[2] if efix is None else efix; o.s = np.exp(r.x[:2]); o.fl = 1 / (1 + np.exp(-r.x[3:])); o.f = f; o.cell = cell
    return o
def score_errors(o, dv, V, dS, w, host):
    """host-clustered sandwich covariance of (ln s_b, ln s_r, e, ...)"""
    W = w / w.sum(); nc = len(o.fl) // 2; col = (o.cell >= nc)
    H = np.zeros((len(o.x),) * 2); h = 1e-4
    for k in range(len(o.x)):
        a = o.x.copy(); a[k] += h; b = o.x.copy(); b[k] -= h; H[k] = (o.f(a)[1] - o.f(b)[1]) / (2 * h)
    sg = V * o.s[col.astype(int)] * 10 ** (o.e * dS); u2 = (dv / sg) ** 2; G = np.exp(-u2 / 2) / (sg * 2.5066282746)
    F = o.fl[o.cell]; p = (1 - F) * G + F / (2 * VW); d = W * (1 - F) * G / p * (u2 - 1); q = W * (1 / (2 * VW) - G) / p * F * (1 - F)
    n = host.max() + 1; J = np.zeros((n, len(o.x)))
    J[:, 0] = np.bincount(host, d * ~col, n); J[:, 1] = np.bincount(host, d * col, n); J[:, 2] = np.bincount(host, d * dS * np.log(10), n)
    for k in range(2 * nc): J[:, 3 + k] = np.bincount(host, q * (o.cell == k), n)
    good = np.diag(H) > 1e-9; ix = np.where(good)[0]; Hi = np.linalg.inv(H[np.ix_(ix, ix)])
    Cv = np.zeros_like(H); Cv[np.ix_(ix, ix)] = Hi @ (J[:, ix].T @ J[:, ix]) @ Hi
    return Cv

def ring_fit_profile(dv, V, s, R, w):
    """floor-free numbers in projected rings at fixed width s, then the double power law"""
    k = np.digitize(R, PR) - 1; n = len(PR) - 1; sg = V * s; G = np.exp(-(dv / sg) ** 2 / 2) / (sg * 2.5066282746)
    F = np.full(n, 0.4); tot = np.bincount(k, w, n)
    for _ in range(80):
        p = (1 - F[k]) * G / ((1 - F[k]) * G + F[k] / (2 * VW)); F = 1 - np.bincount(k, w * p, n) / tot
        F = np.clip(F, 1e-3, 1 - 1e-3)
    mem = tot * (1 - F); var = np.bincount(k, w * w * p * p, n) + np.bincount(k, w * w * p * (1 - p), n)
    return mem, np.sqrt(var)
PRM = np.sqrt(PR[1:] * PR[:-1]); 
_gl, _gw = np.polynomial.legendre.leggauss(3)
_RR = np.concatenate([np.sqrt(PR[:-1] ** 2 + (PR[1:] ** 2 - PR[:-1] ** 2) * (x + 1) / 2) for x in _gl]); _WW = np.concatenate([np.pi * (PR[1:] ** 2 - PR[:-1] ** 2) * w / 2 for w in _gw])
def ring_counts(p, rb):
    r = _RR[:, None] * np.sqrt(1 + _t ** 2); S = 2 * trap(dens(r, p, rb), _RR[:, None] * _t, axis=1)
    return (S * _WW).reshape(3, -1).sum(0)
def fit_profile(mem, err, rb=150.0, single=False):
    if single:                            # one slope from 30 to 300 kpc, as RBS1
        u = PR[1:] <= 300; gs = np.linspace(1.3, 4, 271); ch = []
        for s in gs: m = ring_counts((s, s), rb)[u]; A = (m * mem[u] / err[u] ** 2).sum() / (m * m / err[u] ** 2).sum(); ch.append((((A * m - mem[u]) / err[u]) ** 2).sum())
        return np.array([gs[np.argmin(ch)]] * 2), min(ch)
    def f(t):
        m = ring_counts(t, rb); A = (m * mem / err ** 2).sum() / (m * m / err ** 2).sum()
        return np.r_[(A * m - mem) / err, (t[0] - 1.0) / 1.0, (t[1] - 3.0) / 1.0]      # wide priors
    r = least_squares(f, [1.0, 3.0], bounds=([-1.0, 1.3], [2.9, 7.0]), diff_step=1e-3, xtol=1e-5, ftol=1e-6)
    return r.x, 2 * r.cost

# ---------------------------------------------------------------- sample handling
def load(): return dict(np.load(CACHE))
def linfit(X, y, w=None):
    A = np.c_[np.ones(len(y)), X]
    if w is not None: A = A * np.sqrt(w)[:, None]; y = y * np.sqrt(w)
    return np.linalg.lstsq(A, y, rcond=None)[0]
def cal_sel(D): return np.isfinite(D["mv"]) & (D["mM"] >= 10.6) & (D["mM"] <= 11.5)
def calibrate(D, idx=None):
    """per colour log Sigma_Re = a + b log v + c (logM - 11); idx = resampled MaNGA rows"""
    s = cal_sel(D); out = {}
    for c in (0, 1):
        k = np.where(s & (D["mred"] == bool(c)))[0]
        if idx is not None: k = idx.choice(k, len(k))
        X = np.c_[np.log10(D["mv"][k]), D["mM"][k] - 11]; b = linfit(X, D["mS"][k]); res = D["mS"][k] - b[0] - X @ b[1:]
        out[c] = np.r_[b, res.std(ddof=3)]
    return out
def cells(M, z): return (np.floor((M - 10.9) / 0.1 + 1e-9).astype(int).clip(0, 3)) * 10 + np.floor((z - 0.02) / 0.02).astype(int)
def host_weights(red, cell, mult, has, blue_too=False):
    n = cell.max() + 1
    b = np.bincount(cell[~red & has], mult[~red & has], n); r = np.bincount(cell[red & has], mult[red & has], n)
    w = np.where(red, np.where(r > 0, b / np.maximum(r, 1e-9), 0)[cell], 1.0)
    if blue_too: w = np.where(~red & (r[cell] == 0), 0.0, w)
    for c in (True, False):
        m = red == c; t = (w * mult * has)[m].sum()
        if t > 0: w[m] *= (mult * has)[m].sum() / t
    return w

class Cfg:
    def __init__(s, **k):
        s.a0 = "canonical"; s.zlo, s.zhi = 0.02, 0.16; s.pairw = False; s.Scell = False; s.redslope = False; s.detrend = False; s.needv = True
        s.rb = 150.0; s.own = True; s.wshift = 0.0; s.tab = 4; s.calib = True; s.rin, s.rout = 30., 300.; s.beta = None; s.two = False; s.single = False; s.oldavg = False
        s.__dict__.update(k)

def expected_S(D, cal, cfg):
    red = D["hred"].astype(bool); c = np.array([cal[0], cal[1]])[red.astype(int)]
    if not cfg.calib: return np.log10(D["hv"])
    return c[:, 0] + c[:, 1] * np.log10(D["hv"]) + c[:, 2] * (D["hM"] - 11)

def measure(D, cfg, rng=None, dvs=None, prof=None, foot=("canonical", "alt"), errors=False, part2=True):
    """One full pass. rng given = one bootstrap draw of hosts and MaNGA galaxies."""
    red = D["hred"].astype(bool); sel = (D["hz"] > cfg.zlo) & (D["hz"] < cfg.zhi)
    if cfg.needv: sel &= np.isfinite(D["hv"])
    mult = np.zeros(len(red))
    if rng is None: mult[sel] = 1
    else:
        for c in (True, False):
            k = np.where(sel & (red == c))[0]; mult += np.bincount(rng.choice(k, len(k)), minlength=len(red))
    cal = calibrate(D, rng); S = expected_S(D, cal, cfg) if cfg.needv else np.zeros(len(red))
    pi, R, dv = D["pi"].astype(int), D["pR"], (D["pdv"] if dvs is None else dvs)
    inn = (R >= cfg.rin) & (R < cfg.rout) & (np.abs(dv) < VW); npair = np.bincount(pi[inn], minlength=len(red)); has = (npair > 0) & sel
    cell = cells(D["hM"], D["hz"].clip(0.0201, 0.1599))
    if cfg.Scell: cell = cell * 40 + np.floor((np.nan_to_num(S, nan=2.2) - 1.4) / 0.05).astype(int).clip(0, 39)
    if cfg.detrend:
        k = has; X = np.c_[red[k], D["hM"][k] - 11.1]; b = linfit(X, S[k], mult[k]); S = S - b[2] * (D["hM"] - 11.1)
    hw = host_weights(red, cell, mult, has, cfg.Scell) * mult
    o = {}
    b = has & ~red; S0 = np.average(S[b], weights=hw[b]); dS = S - S0
    k = np.where(inn & (hw[pi] > 0) & sel[pi])[0]; h = pi[k]; col = red[h].astype(int)
    w = hw[h] / (1 if cfg.pairw else npair[h]); ring = np.digitize(R[k], RINGS[1:-1])
    a0 = A0["canonical"]; V = vh(D["hM"][h], a0)          # the fit scale; the other footing only rescales s
    f0 = fit_speed(dv[k], V, dS[h], ring, col, w, 4, "0")
    if cfg.redslope:
        r = col == (0 if cfg.redslope == "blue" else 1); fr = fit_speed(dv[k][r], V[r], dS[h][r], ring[r], col[r], w[r], 4, "e"); fe = fit_speed(dv[k], V, dS[h], ring, col, w, 4, fr.e)
    else: fe = fit_speed(dv[k], V, dS[h], ring, col, w, 4, "e")
    o["e"] = fe.e; o["S0"] = S0; o["s0"] = f0.s; o["sS"] = fe.s; o["dSred"] = np.average(dS[has & red], weights=hw[has & red]); o["fl"] = f0.fl; o["nh"] = [int(((hw > 0) & has & (red == c)).sum()) for c in (False, True)]; o["neff"] = [float(hw[m].sum() ** 2 / (hw[m] ** 2).sum()) for m in (has & ~red, has & red)]
    if errors: o["cov"] = score_errors(fe, dv[k], V, dS[h], w, h); o["cov0"] = score_errors(f0, dv[k], V, dS[h], w, h)
    # number profile, all hosts of the sample, pairs to 450 kpc, weight = host weight
    if prof is None:
        pw = hw[pi] * sel[pi]; kk = np.where((pw > 0) & (np.abs(dv) < VW))[0]; pr = {}; raw = {}
        for c in (0, 1):
            j = kk[red[pi[kk]] == bool(c)]; raw[c] = ring_fit_profile(dv[j], vh(D["hM"][pi[j]], a0), f0.s[c], R[j], pw[j]); pr[c] = fit_profile(*raw[c], rb=cfg.rb, single=cfg.single)[0]
        # joint shape: inverse-variance mean of the two normalised profiles
        m = [raw[c][0] / raw[c][0].sum() for c in (0, 1)]; er = [raw[c][1] / raw[c][0].sum() for c in (0, 1)]
        iv = [1 / x ** 2 for x in er]; jm = (m[0] * iv[0] + m[1] * iv[1]) / (iv[0] + iv[1]); je = (iv[0] + iv[1]) ** -0.5
        pj, chi = fit_profile(jm, je, rb=cfg.rb); o["prof"] = [pr[0], pr[1], pj]; o["raw"] = raw; o["chij"] = chi
        use = pr if cfg.own else {0: pj, 1: pj}
        A = (raw[0][0] * raw[1][0] / raw[0][1] ** 2).sum() / (raw[1][0] ** 2 / raw[0][1] ** 2).sum()
        o["chi_shape"] = ((raw[0][0] - A * raw[1][0]) ** 2 / (raw[0][1] ** 2 + A * A * raw[1][1] ** 2)).sum()
    else: use = {0: prof, 1: prof}
    if part2: o["W"], o["bW"] = weigh(D, cfg, rng, D["hM"], S, S0, red, hw * has, dict(foot=foot))
    for ft in foot:
        a = A0[ft]; q = {}
        for c in (0, 1):
            T = sigma_table(use[c], a, cfg.rb) if cfg.beta is None else sigma_table_beta(use[c], a, cfg.rb, cfg.beta[c]); j = col == c; om = w[j] * (1 if cfg.oldavg else np.maximum(1 - f0.fl[ring[j] + 4 * c], 0.02))
            if cfg.two: T = T * two_body(np.average(D["pq"][k][j], weights=om))
            cu = s_curve(T, R[k][j], D["hM"][h][j], om); rs = (a0 / a) ** 0.25
            q["N0", c] = n_of_s(cu, f0.s[c] * rs); q["NS", c] = n_of_s(cu, fe.s[c] * rs); q["k", c] = dlnN_dlns(cu, f0.s[c] * rs)
        o[ft] = dict(N0=[q["N0", 0], q["N0", 1]], NS=[q["NS", 0], q["NS", 1]], X0=q["N0", 1] / q["N0", 0], XS=q["NS", 1] / q["NS", 0], k=[q["k", 0], q["k", 1]])
        o[ft]["slopeN"] = o["e"] * (q["k", 0] + q["k", 1]) / 2
        if part2: o[ft]["W"] = o["W"][ft]; o[ft]["R"] = [o[ft]["N0"][c] - o["W"][ft][c] for c in (0, 1)]; o[ft]["bW"] = o["bW"][ft]
    return o

def w_values(D, tab, a0):
    """times the light's star mass: baryons the law needs for the weighed mass, twice, over the DESI star mass"""
    M = 10 ** D["mt%d" % tab]; r = D["rh%d" % tab] / 206264.806 * D["mDA"] * 1e3
    g = GN * M * MSUN / (r * KPC) ** 2
    return 2 * M * g / (g + a0) / 10 ** D["mM"]
def weigh(D, cfg, rng, hM, S, S0, red, hw, k2):
    good = (D["mM"] >= 10.8) & (D["mM"] <= 11.4) & (D["mt%d" % cfg.tab] > 8) & (D["rh%d" % cfg.tab] > 0) & np.isfinite(D["mt%d" % cfg.tab])
    if getattr(cfg, "q3", False): good &= D["mQ"] == 3
    if getattr(cfg, "mzlo", 0): good &= D["mz"] > cfg.mzlo
    W, B = {f: [0, 0] for f in k2["foot"]}, {f: [0, 0] for f in k2["foot"]}
    for c in (0, 1):
        k = np.where(good & (D["mred"] == bool(c)))[0]
        if rng is not None: k = rng.choice(k, len(k))
        X = np.c_[D["mS"][k] - S0, D["mM"][k] - 11.1]; h = (red == bool(c)) & (hw > 0)
        for f in k2["foot"]:
            b = linfit(X, np.log(w_values(D, cfg.tab, A0[f])[k])); p = b[0] + b[1] * (S[h] - S0) + b[2] * (hM[h] - 11.1)
            W[f][c] = np.average(np.exp(p / 2), weights=hw[h]) ** 2 * 10 ** cfg.wshift; B[f][c] = b[1] / np.log(10)
    return W, B

# ---------------------------------------------------------------- words
def lo_hi(x): return np.percentile(x, [2.275, 97.725])
def word1(XS, d):
    a, b = lo_hi(XS); l = lo_hi(d)[0]; one = a <= 0 <= b; above = a > 0; drop = l > 0
    return "CENTRAL SPEED CARRIES IT" if one and drop else "COLOUR KEEPS IT" if above and not drop else "SHARED" if above and drop else "CANNOT TELL"
def word2(R, sg):
    if R[1] - 2 * sg[1] > 1.5: return "RED STILL SHORT"
    if R[1] + 2 * sg[1] < 0 or R[0] + 2 * sg[0] < 0: return "TOO HEAVY INSIDE"
    if sg[1] < 0.5 and 0 < R[1] < 1.5 and 0 < R[0] < 0.8: return "WEIGHING CLOSES IT"
    return "CANNOT TELL"
_D = None
def _boot(a):
    global _D
    if _D is None: _D = load()
    cfg, seed = a; o = measure(_D, cfg, np.random.default_rng(seed)); r = [o["e"], o["dSred"], o["S0"]]
    for f in A0:
        q = o[f]; r += [np.log(q["X0"]), np.log(q["XS"])] + q["N0"] + list(q["W"]) + list(q["R"]) + list(q["bW"]) + [q["slopeN"]] + q["NS"]
    return r
def boots(cfg, n, pool, seed=1000 + S_.SEED):
    B = np.array(pool.map(_boot, [(cfg, seed + i) for i in range(n)], chunksize=4)); d = dict(e=B[:, 0], dSred=B[:, 1])
    for j, f in enumerate(A0):
        x = B[:, 3 + 13 * j:16 + 13 * j]; d[f] = dict(lX0=x[:, 0], lXS=x[:, 1], N0=x[:, 2:4], W=x[:, 4:6], R=x[:, 6:8], bW=x[:, 8:10], slopeN=x[:, 10], NS=x[:, 11:13])
    return d
def report(name, D, cfg, n, pool, full=False):
    t = time.time(); o = measure(D, cfg); b = boots(cfg, n, pool)
    if cfg.Scell:                # the matched X stands in for X_S; X0 is that of the unmatched sample, same host draws
        c0 = Cfg(**{**cfg.__dict__, "Scell": False}); o0 = measure(D, c0); b0 = boots(c0, n, pool)
        for f in A0: o[f]["XS"] = o[f]["X0"]; b[f]["lXS"] = b[f]["lX0"]; o[f]["X0"] = o0[f]["X0"]; b[f]["lX0"] = b0[f]["lX0"]
        say("   (matched: hosts used blue %d red %d, effective number %.0f / %.0f; N, W, R below are those of the matched hosts)" % (*o["nh"], *o["neff"]))
    J = dict(e=o["e"], e_err=b["e"].std(), S0=o["S0"], dS_red=o["dSred"])
    say("[%s] e = %+.3f +- %.3f   S0 = %.3f, red minus blue in S = %.3f   (%d draws, %.0f s)" % (name, o["e"], b["e"].std(), o["S0"], o["dSred"], n, time.time() - t))
    if full:
        say("   profile (a, b): blue %s red %s joint %s chi2 %.1f; blue against red ring shape chi2 %.1f for 9; floor shares blue %s red %s" % tuple([np.round(x, 2) for x in o["prof"]] + [o["chij"], o["chi_shape"], np.round(o["fl"][:4], 2), np.round(o["fl"][4:], 2)]))
    for f in A0:
        q, B = o[f], b[f]; w1 = word1(B["lXS"], B["lX0"] - B["lXS"]); sg = B["R"].std(0); w2 = word2(q["R"], sg)
        say("   %-9s X0 %.2f [%.2f, %.2f]  X_S %.2f [%.2f, %.2f]  ln drop %.3f [%.3f, %.3f]  -> %s" % (f, q["X0"], *np.exp(lo_hi(B["lX0"])), q["XS"], *np.exp(lo_hi(B["lXS"])), np.log(q["X0"] / q["XS"]), *lo_hi(B["lX0"] - B["lXS"]), w1))
        say("             N red %.2f+-%.2f blue %.2f+-%.2f | W red %.2f+-%.2f blue %.2f+-%.2f | R red %.2f+-%.2f blue %.2f+-%.2f  -> %s" % (q["N0"][1], B["N0"][:, 1].std(), q["N0"][0], B["N0"][:, 0].std(), q["W"][1], B["W"][:, 1].std(), q["W"][0], B["W"][:, 0].std(), q["R"][1], sg[1], q["R"][0], sg[0], w2))
        if full: say("             slope with ln central speed: ln N %.2f+-%.2f; ln W red %.2f+-%.2f blue %.2f+-%.2f; N at S0 red %.2f blue %.2f" % (q["slopeN"], B["slopeN"].std(), q["bW"][1], B["bW"][:, 1].std(), q["bW"][0], B["bW"][:, 0].std(), q["NS"][1], q["NS"][0]))
        J[f] = dict(X0=q["X0"], X0_sig_ln=B["lX0"].std(), X0_2sig=list(np.exp(lo_hi(B["lX0"]))), XS=q["XS"], XS_sig_ln=B["lXS"].std(), XS_2sig=list(np.exp(lo_hi(B["lXS"]))), drop=np.log(q["X0"] / q["XS"]), drop_2sig=list(lo_hi(B["lX0"] - B["lXS"])),
                    word1=w1, N_blue_red=q["N0"], N_err=list(B["N0"].std(0)), W_blue_red=list(q["W"]), W_err=list(B["W"].std(0)), R_blue_red=list(q["R"]), R_err=list(sg), word2=w2, slope_lnN=q["slopeN"], slope_lnN_err=B["slopeN"].std(), slope_lnW_blue_red=list(q["bW"]), slope_lnW_err=list(B["bW"].std(0)))
    store(name, J); return o, b

# ---------------------------------------------------------------- controls
PROF = np.array([1.0, 3.0]); FL = np.array([0.10, 0.2, 0.35, 0.5])
def mock(D, cfg, rng, e, N, cal, shuffle=False):
    """companion speeds at the real pair places: width from the law at S0, times 10^(e (S_true - S0))"""
    red = D["hred"].astype(bool); S = expected_S(D, cal, cfg); pi = D["pi"].astype(int); R = D["pR"]
    has = np.zeros(len(red), bool); has[pi[(R < 300)]] = True; has &= np.isfinite(S)
    S0 = S[has & ~red].mean(); St = S + rng.normal(size=len(S)) * np.array([cal[0][3], cal[1][3]])[red.astype(int)]
    T = sigma_table(PROF, A0["canonical"]); lN = np.log10(np.array(N))[red.astype(int)][pi]
    sg = vh(D["hM"][pi], A0["canonical"]) * np.sqrt(10 ** (lN / 2) * interp2(T, R, D["hM"][pi] + lN)) * 10 ** (e * np.nan_to_num(St - S0)[pi])
    mem = rng.random(len(pi)) > FL[np.digitize(R, RINGS[1:-1])]
    dv = np.where(mem, rng.normal(size=len(pi)) * sg, rng.uniform(-VW, VW, len(pi)))
    return np.where(np.abs(dv) < VW, dv, VW * 0.999)
def _mock(a):
    global _D
    if _D is None: _D = load()
    e, N, seed, sh = a; rng = np.random.default_rng(seed); cfg = Cfg(detrend=(sh == 2)); cal = calibrate(_D); dv = mock(_D, cfg, rng, e, N, cal); D = _D
    if sh:                                            # shuffle v among hosts of one colour within mass cells
        D = dict(_D); v = D["hv"].copy(); mc = np.floor((D["hM"] - 10.9) / 0.1).astype(int).clip(0, 3) + 10 * D["hred"].astype(int); has = np.isfinite(v)
        for q in np.unique(mc): k = np.where((mc == q) & has)[0]; v[k] = v[rng.permutation(k)]
        D["hv"] = v
    o = measure(D, cfg, None, dv, PROF, ("canonical",), True, False); k = np.mean(o["canonical"]["k"]); Cv, C0 = o["cov"], o["cov0"]
    return [o["e"], np.sqrt(Cv[2, 2]), np.log(o["canonical"]["XS"]), k * np.sqrt(Cv[0, 0] + Cv[1, 1] - 2 * Cv[0, 1]), np.log(o["canonical"]["X0"]), k * np.sqrt(C0[0, 0] + C0[1, 1]), *o["canonical"]["N0"]]

def controls(pool):
    D = load(); red = D["hred"].astype(bool); say("== CONTROLS (no real companion speed read) ==")
    has = np.zeros(len(red), bool); has[D["pi"][D["pR"] < 300].astype(int)] = True; v = np.isfinite(D["hv"])
    J = dict(lone=[int((~red).sum()), int(red.sum())], with_pairs=[int((has & ~red).sum()), int((has & red).sum())], with_pairs_and_v=[int((has & v & ~red).sum()), int((has & v & red).sum())])
    pin = D["pR"] < 300; ph = D["pi"].astype(int); J["pairs"] = [int((pin & v[ph] & (red[ph] == c)).sum()) for c in (False, True)]; J["pairs_all"] = [int((pin & (red[ph] == c)).sum()) for c in (False, True)]
    h45 = np.zeros(len(red), bool); h45[ph] = True; J["with_pairs_to_450_and_v"] = [int((h45 & v & (red == c)).sum()) for c in (False, True)]
    say("counts [blue, red]:", J)
    for c, n in ((0, "blue"), (1, "red")):
        m = has & v & (red == bool(c)); k = cal_sel(D) & (D["mred"] == bool(c))
        say("  %s v median %.0f, 16-84 %s; v error/v hosts %.3f, MaNGA calibration %.3f; calibration galaxies %d, z median %.3f against hosts %.3f" % (n, np.median(D["hv"][m]), np.round(np.percentile(D["hv"][m], [16, 84])), np.median((D["hve"] / D["hv"])[m]), np.median((D["mve"] / D["mv"])[k]), k.sum(), np.median(D["mz"][k]), np.median(D["hz"][m])))
        mm = m & (D["hMW"] > 8); kk = k & (D["mMW"] > 8); say("  %s star mass DESI less Wisconsin: hosts %+.3f, MaNGA %+.3f" % (n, np.median((D["hM"] - D["hMW"])[mm]), np.median((D["mM"] - D["mMW"])[kk])))
    cal = calibrate(D); say("  calibration (a, slope log v, slope log M, scatter): blue", np.round(cal[0], 3), "red", np.round(cal[1], 3)); J["cal"] = {"blue": list(cal[0]), "red": list(cal[1])}
    # KA3
    rng = np.random.default_rng(3); s = cal_sel(D)
    for c, n in ((0, "blue"), (1, "red")):
        k = np.where(s & (D["mred"] == bool(c)))[0]; sl = []
        for _ in range(200):
            p = rng.permutation(k); a, b = p[:len(p) // 2], p[len(p) // 2:]; X = lambda q: np.c_[np.log10(D["mv"][q]), D["mM"][q] - 11]
            f = linfit(X(a), D["mS"][a]); sl.append(linfit((f[0] + X(b) @ f[1:])[:, None], D["mS"][b])[1])
        say("  KA3 %s slope on the other half %.3f +- %.3f" % (n, np.mean(sl), np.std(sl))); J["KA3_" + n] = [np.mean(sl), np.std(sl)]
    # law and Jeans checks: a pure power law tracer in a flat-speed field gives V / sqrt(gamma)
    z = 100 * _t; r = np.hypot(100, z); n = r ** -3.0; sg = np.sqrt(trap(n * z * z / r / r, z) / trap(n, z)); say("  Jeans check, flat speed, slope 3: %.4f against %.4f" % (sg, 3 ** -0.5))
    # W planted
    for f, a0 in A0.items():
        D2 = dict(D); W0 = 1.7; r = D["rh4"] / 206264.806 * D["mDA"] * 1e3; b = GN * W0 / 2 * 10 ** D["mM"] * MSUN / (r * KPC) ** 2
        D2["mt4"] = np.log10(law(b, a0) * (r * KPC) ** 2 / GN / MSUN); w = w_values(D2, 4, a0); w = w[np.isfinite(w)]; say("  KA5 planted W 1.7, %s: back %.5f to %.5f" % (f, w.min(), w.max()))
    # mocks
    def run(tag, e, N, n, seed, sh=False):
        B = np.array(pool.map(_mock, [(e, N, seed + S_.SEED + i, sh) for i in range(n)], chunksize=4)); lx = np.log(N[1] / N[0]); tr = 0 if sh else e
        r = dict(e_true=e, e=B[:, 0].mean(), e_sd=B[:, 0].std(), e_cover=np.mean(np.abs(B[:, 0] - tr) < B[:, 1]), lnXS_true=lx, lnXS=B[:, 2].mean(), lnXS_sd=B[:, 2].std(), lnXS_cover=np.mean(np.abs(B[:, 2] - lx) < B[:, 3]), lnX0=B[:, 4].mean(), lnX0_sd=B[:, 4].std(), N_blue=B[:, 6].mean(), N_red=B[:, 7].mean())
        # word shares using the mock errors
        XS, sX, d = B[:, 2], B[:, 2].std(), B[:, 4] - B[:, 2]; sd = d.std(); drop = d > 2 * sd; up = XS > 2 * sX; one = np.abs(XS) <= 2 * sX
        r["words"] = dict(CARRIES=np.mean(one & drop), KEEPS=np.mean(up & ~drop), SHARED=np.mean(up & drop), CANNOT=np.mean(~((one & drop) | up)))
        say("  %s:" % tag, " ".join("%s %.3f" % (k, x) for k, x in r.items() if k != "words"), "| words", {k: round(float(x), 2) for k, x in r["words"].items()}); J[tag] = r; return r
    r = run("KA1 e 0.35, N 1.2 / 2.2", 0.35, (1.2, 2.2), 120, 100)
    dS = None; o = measure(D, Cfg(), None, mock(D, Cfg(), np.random.default_rng(0), 0.3, (1.2, 1.2), cal), PROF, ("canonical",), False, False); dS = o["dSred"]; X = 2.4; k = np.mean(o["canonical"]["k"]); ec = np.log(X) / (k * np.log(10) * dS)
    say("  red less blue in S = %.3f; slope that alone gives X0 = 2.4: e = %.2f" % (dS, ec)); J["e_full"] = ec
    run("twin CARRIED", ec, (1.2, 1.2), 120, 500); run("twin KEPT", 0.0, (1.2, 1.2 * X), 120, 900); run("twin HALF", ec / 2, (1.2, 1.2 * X ** 0.5), 120, 1300)
    run("KA2 shuffled v", ec, (1.2, 1.2), 40, 1700, True)
    run("KA2 shuffled v, S less its mass trend", ec, (1.2, 1.2), 40, 1700, 2)
    store("controls", J)

def headline(pool):
    D = load(); say("== HEADLINE ==")
    q = measure(D, Cfg(needv=False), part2=False)
    say("KA4 all lone hosts with companions, no central speed asked, e = 0: N red / blue canonical %.2f / %.2f (record 3.08 / 1.28), alt %.2f / %.2f" % (q["canonical"]["N0"][1], q["canonical"]["N0"][0], q["alt"]["N0"][1], q["alt"]["N0"][0])); store("KA4", {f: q[f]["N0"] for f in A0})
    o, b = report("headline", D, Cfg(), NBOOT, pool, True)
    for c, n in ((0, "blue"), (1, "red")): say("   ring members %s:" % n, np.round(o["raw"][c][0], 1), "+-", np.round(o["raw"][c][1], 1))

ROWS = [("matched in S cells", dict(Scell=True)), ("slope from red alone", dict(redslope=True)), ("pairs weighted", dict(pairw=True)), ("z below 0.1", dict(zhi=0.1)), ("z above 0.1", dict(zlo=0.1)),
        ("S less its star mass trend", dict(detrend=True)), ("JAM table 2", dict(tab=2)), ("JAM table 3", dict(tab=3)), ("JAM table 5", dict(tab=5)), ("W +0.05 dex", dict(wshift=0.05)), ("W -0.05 dex", dict(wshift=-0.05)),
        ("orbits: beta red +0.25, blue -0.25", dict(beta=(-.25, .25))), ("orbits: beta red -0.25, blue +0.25", dict(beta=(.25, -.25))), ("two-body force", dict(two=True)), ("extra: v as it stands", dict(calib=False)), ("extra: slope from blue alone", dict(redslope="blue")), ("extra: one common profile", dict(own=False)), ("extra: pairs 30-200", dict(rout=200.)), ("extra: pairs 75-300", dict(rin=75.)), ("extra: Qual 3 only", dict(q3=True)), ("extra: MaNGA z above 0.04", dict(mzlo=0.04)), ("extra: break radius 80 kpc", dict(rb=80.)), ("extra: break radius 300 kpc", dict(rb=300.))]
def rows(pool, which=None):
    D = load(); say("== ROWS ==")
    for n, k in ROWS: report(n, D, Cfg(**k), 200, pool)

def extras():
    """side checks, no word"""
    D = load(); cfg = Cfg(); cal = calibrate(D); red = D["hred"].astype(bool); o = measure(D, cfg); S = expected_S(D, cal, cfg); lw = np.zeros(len(red)); J = {}; say("== SIDE CHECKS ==")
    good = (D["mM"] >= 10.8) & (D["mM"] <= 11.4) & (D["mt4"] > 8) & (D["rh4"] > 0)
    for c, n in ((0, "blue"), (1, "red")):
        j = good & (D["mred"] == bool(c)); b = linfit(np.c_[D["mS"][j] - o["S0"], D["mM"][j] - 11.1], np.log(w_values(D, 4, A0["canonical"])[j])); m = red == bool(c)
        lw[m] = (b[0] + b[1] * (S[m] - o["S0"]) + b[2] * (D["hM"][m] - 11.1)) / np.log(10); say("  ln W fit %s (canonical):" % n, np.round(b, 3), "galaxies", int(j.sum()), "z median %.3f" % np.median(D["mz"][j]))
    pi = D["pi"].astype(int); k = np.where(np.isfinite(D["hv"])[pi] & (D["pR"] < 300))[0]; h = pi[k]; npair = np.bincount(h, minlength=len(red)); has = npair > 0
    hw = host_weights(red, cells(D["hM"], D["hz"].clip(0.0201, 0.1599)), np.ones(len(red)), has); k = k[hw[h] > 0]; h = pi[k]; w = hw[h] / npair[h]; ring = np.digitize(D["pR"][k], RINGS[1:-1]); col = red[h].astype(int); dv = D["pdv"][k]; dS = S[h] - o["S0"]
    for n, lm in (("light", 0 * lw), ("weighed", lw)):
        V = vh(D["hM"][h] + lm[h], A0["canonical"]); f = fit_speed(dv, V, dS, ring, col, w, 4); f0 = fit_speed(dv, V, dS, ring, col, w, 4, "0"); Cv = score_errors(f, dv, V, dS, w, h)
        J[n] = [f.e, Cv[2, 2] ** 0.5, (f0.s[1] / f0.s[0]) ** 4]; say("  star masses from %s: e = %.3f +- %.3f; (s_red / s_blue)^4 with e = 0: %.2f (no profile correction)" % (n, *J[n]))
    s = cal_sel(D)
    for c, n in ((0, "blue"), (1, "red")):
        j = s & (D["mred"] == bool(c)); X = np.c_[np.log10(D["mv"][j]), D["mM"][j] - 11, np.log10(D["mz"][j] / 0.05)]; b = linfit(X, D["mS"][j]); r = D["mS"][j] - b[0] - X @ b[1:]; A = np.c_[np.ones(j.sum()), X]; er = np.sqrt(np.linalg.inv(A.T @ A)[3, 3] * r.var())
        q = has & (red == bool(c)) & (D["hMW"] > 8); m = linfit(np.c_[S[q], D["hM"][q] - 11.1], (D["hMW"] - D["hM"])[q])
        J[n] = [b[3], er, m[1]]; say("  %s: redshift term of the S calibration %+.3f +- %.3f per dex of z; log mass Wisconsin less DESI rises %.2f per dex of S at fixed DESI mass" % (n, *J[n]))
    store("side_checks", J)

if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    os.makedirs(TMP, exist_ok=True)
    if st in ("all", "prep"): open(OUT, "w").write("KND1 blind second program\n"); os.path.exists(JSN) and os.remove(JSN); prep()
    if st in ("all", "extras"): extras() if st == "extras" else None
    if st not in ("prep", "extras"):
        with Pool(S_.NP) as pool:
            if st in ("all", "controls"): controls(pool)
            if st in ("all", "headline"): headline(pool)
            if st in ("all", "rows"): rows(pool)
            if st == "all": extras()
