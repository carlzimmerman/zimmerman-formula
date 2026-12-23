#!/usr/bin/env python3
"""ETM1 functions (FROZEN_CRITERIA.md): stars weighed by motion, seven ties to the gate's published star-mass scale, headline shift and its error. Used by etm1_checks.py and etm1_real.py. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); TMP = os.environ["ETM1_TMP"]; d = dict(np.load(os.path.join(TMP, "prep.npz"))); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G, MS, KPC = 6.6743e-11, 1.98847e30, 3.0857e19; K7 = 67.7 / 70.; LK = np.log10(K7)
EDG = np.array([9.5, 10.3, 10.6, 10.8, 11.0]); SHARE = np.array([.402, .218, .191, .189]); SIX = (2, 3, 4, 5, 8, 9); HALO = (4, 5, 8, 9); ROUTES = ("G", "K", "WG", "WK", "DG", "DK", "L"); Q, Z = d["m_Qual"], d["m_z"]; RED = d["m_ur"] > float(d["cut"]); NG = len(Q); BIAS = 0.0      # BIAS: sabotage, dex on every weighed mass
S_ = json.load(open(os.path.join(REPO, "closure_2026_12_21", "CLD_ten_cluster_doors", "CLD08_star_masses", "cld08_scale.json")))["ssp"]; KR = lambda z: np.interp(z, S_["z"], S_["K"])
med = lambda ks, n: np.nanmedian(np.array([d[f"h{k}_{n}"] for k in ks]), axis=0)
def rest_light(red):
    """log r light, h = 0.7, at rest, freed of the Milky Way's dust; the table has none of the three"""
    fac = np.where(red, 1., .5); return d["m_Lum_tot_MGE"] + 2 * LK + .4 * fac * (KR(Z) + 2.5 * np.log10(1 + Z)) + .4 * 2.285 * np.nan_to_num(d.get("m_ebv", np.zeros(NG)))
def fgas(lm): return 10 ** (-.69 * lm + 6.63)
def stars(case, foot, tabs=SIX, radius="half", red=RED):
    """log of the whole star mass: twice what lies inside the half-light sphere (or the sphere R_e over its share of the light)"""
    if radius == "half": Mt = med(tabs, "log_Mt_rhalf") + LK + BIAS; r = med(tabs, "rhalf_arcsec") / 206265 * d["m_DA"] * 1e3 * K7; sh = .5
    else: Mt = med(tabs, "log_Mt_Re") + LK + BIAS; r = d["m_Re_arcsec_MGE"] / 206265 * d["m_DA"] * 1e3 * K7; sh = 10 ** (d["h2_log_Mt_Re"] - d["h2_log_ML_dyn"] - d["m_Lum_tot_MGE"])
    if case == "halo":
        t = [k for k in tabs if k in HALO + (6, 7)] or HALO; b = med(t, "log_Ms_rhalf" if radius == "half" else "log_Ms_Re") + LK + BIAS
    elif case == "none": b = Mt
    else: g = G * 10 ** Mt * MS / (r * KPC) ** 2; b = Mt + np.log10(g / (g + A0[foot]))
    y = b - np.log10(sh)
    if red is not None: f = .3 * fgas(np.clip(y, 9, 12)); y = np.where(red, y, y - np.log10(1 + f))          # late types: part of the paper's cold gas lies inside
    return y
def clip(x, w=None, n=4.):
    x = x[np.isfinite(x)]
    if len(x) < 5: return np.nan, 0
    for _ in range(3): m = np.median(x); s = 1.4826 * np.median(np.abs(x - m)); x = x[np.abs(x - m) < n * max(s, .02)]
    return float(x.mean()), len(x)
def line(A, y, it=4, n=4.):
    k = np.isfinite(y) & np.isfinite(A).all(1)
    for _ in range(it): c = np.linalg.lstsq(A[k], y[k], rcond=None)[0]; e = y - A @ c; s = 1.4826 * np.median(np.abs(e[k])); k = np.isfinite(e) & (np.abs(e) < n * s)
    return c, k
_T = {}
def tie(nm, t, nb=100):
    """gate's mass less the catalogue's: straight line in mass and redshift, by KiDS's type; coefficients and draws. z 0.04 to 0.15"""
    if (nm, t) not in _T:
        c, g, z = d[nm + "_c"], d[nm + "_g"], d[nm + "_z"]; k = (d[nm + "_t"] == t) & (z > .04) & (z < .15) & (g > 9.6) & (g < 11.5); c, g, z = c[k], g[k], z[k]; A = np.c_[np.ones(len(c)), c - 10.8, z - .06]; c0, kk = line(A, g - c); I = np.flatnonzero(kk); rng = np.random.default_rng(7); _T[nm, t] = (c0, np.array([np.linalg.lstsq(A[j], (g - c)[j], rcond=None)[0] for j in (rng.choice(I, len(I)) for _ in range(nb))]), len(I), float(np.std((g - c - A @ c0)[kk])))
    return _T[nm, t]
def mlgate(t, nb=100):
    """the gate's own log mass per r light of KiDS galaxies: line in mass and redshift, z 0.1 to 0.3"""
    if ("ml", t) not in _T:
        k = d["R_t"] == t; m, z, y = d["R_m"][k].astype(float), d["R_z"][k].astype(float), d["R_ml"][k].astype(float); A = np.c_[np.ones(len(m)), m - 10.8, z - .06]; c0, kk = line(A, y); I = np.flatnonzero(kk); rng = np.random.default_rng(8); I2 = rng.choice(I, min(len(I), 40000), replace=False); _T["ml", t] = (c0, np.array([np.linalg.lstsq(A[j], y[j], rcond=None)[0] for j in (rng.choice(I2, len(I2)) for _ in range(nb))]), len(I), float(np.std((y - A @ c0)[kk])))
    return _T["ml", t]
def scale(route, t, b=None):
    """MaNGA galaxies' mass on the gate's scale by a route; b = number of the draw"""
    if route in "GK": return d["m_" + route]
    c0, cb, _, _ = tie(route, t); c = c0 if b is None else cb[b % len(cb)]; m = d["m_" + route[0]]; return m + c[0] + c[1] * (m - 10.8) + c[2] * (Z - .06)
def lens(t):
    """the gate's own lenses of a type, per bin: early share, mean mass, central speed"""
    ib = np.digitize(d["A_m"], EDG) - 1; il = np.digitize(d["L_m"], EDG) - 1; k = d["A_t"] == t; sh = np.array([np.mean(k[(ib == i) if i else (d["A_m"] < EDG[1])]) for i in range(4)]); mm = np.array([np.mean(10 ** d["A_m"][k & (ib == i)]) for i in range(4)]); sp = [clip(d["L_s"][(d["L_t"] == t) & (il == i)])[0] for i in range(4)]; return sh, mm, np.array(sp)
LENS = {t: lens(t) for t in (0, 1)}
def shift(y, t, sel, idx=None, b=None, match=True, weights=None, linear=False, full=False):
    """d per bin and route, headline S per route and joint. sel: MaNGA galaxies used; idx: bootstrap draw (indices)"""
    sh, mm, sp = LENS[t]; w = SHARE * sh * mm if weights is None else np.asarray(weights, float); w = w / w.sum(); ii = np.arange(NG) if idx is None else idx; ii = ii[sel[ii]]; ls = d["m_lsig"]; o = {}; D = {}
    ref = np.nanmean(np.array([scale(r, t, b) for r in ("WG", "WK")]), axis=0)
    for r in ("WG", "WK", "DG", "DK", "L"):
        m = ref if r == "L" else scale(r, t, b)
        if r == "L": c0, cb, _, _ = mlgate(t); c = c0 if b is None else cb[b % len(cb)]; q = y - LIGHT[t] - (c[0] + c[1] * (m - 10.8) + c[2] * (Z - .06)) - .028
        else: q = y - m
        a = ii[np.isfinite(q[ii]) & np.isfinite(m[ii]) & (m[ii] > 9.5) & (m[ii] < 11.3)]; ok = a[np.isfinite(ls[a])]; cf = line(np.c_[np.ones(len(ok)), m[ok] - 10.8, ls[ok] - 2.25], q[ok])[0] if len(ok) > 30 else np.zeros(3); v = []
        for i in range(4):
            k = a[(m[a] >= EDG[i]) & (m[a] < EDG[i + 1])]; x, n = clip(np.asarray(q[k])); x = float(np.log10(np.mean(10 ** q[k][np.abs(q[k] - x) < .6]))) if linear and n else x; s_, _ = clip(ls[k]); v.append((x + (cf[2] * (sp[i] - s_) if match and np.isfinite(s_) and np.isfinite(sp[i]) else 0.), n, cf[2] * (sp[i] - s_) if np.isfinite(s_) else 0.))
        D[r] = np.array(v); o[r] = float(np.sum(w * D[r][:, 0])); D[r + "_cf"] = cf
    for r in ("G", "K"):                      # few galaxies: their mean offset from the Wisconsin route of the same partner, on the same galaxies
        p = "W" + r; m, m1 = scale(p, t, b), scale(r, t); e = m1 - m; a = ii[np.isfinite(e[ii]) & (m[ii] > 9.8) & (m[ii] < 11.4)]; x, n = clip(e[a], n=3.); o[r] = o[p] - x if n else np.nan; D[r] = (x, n)
    return (o, D, w) if full else o
LIGHT = {}
def setlight(): LIGHT.update({1: rest_light(np.ones(NG, bool)), 0: rest_light(np.zeros(NG, bool))})
setlight()
def head(o, use): return float(np.nanmean([o[r] for r in use]))
