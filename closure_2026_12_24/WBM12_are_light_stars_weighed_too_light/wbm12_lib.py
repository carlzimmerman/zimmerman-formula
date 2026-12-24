"""WBM12 tools. Measured masses: Gaia DR4 double-lined stars with a full orbit (BMS1's file). For each system: what our formula gives for its two stars, how red it is for its light, how heavy it is measured to be.
excess: colour of the system minus the colour two stars on the middle line of our own pairs would have together."""
import os, sys
import numpy as np
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "wbm12"); W11 = os.path.join(ROOT, "closure_2026_12_24/WBM11_what_makes_them_fast"); BMS = os.path.join(ROOT, "closure_2026_12_02/BMS1_binary_mass_scale_and_veto")
sys.path.insert(0, W11); sys.path.insert(0, BMS)
import wbm11_lib as L11
import bms1_mass_scale as B1
from astropy.table import Table
mass, LISTS, CLIP = B1.mass_of_MG, L11.LISTS, .3
_c = np.load(os.path.join(HERE, "wbm12_colours.npz")); grp = lambda c: np.interp(c, _c["bp_rp"], _c["g_rp"])


def track():
    """middle colour at each brightness, stars of all six lists (WBM11's)"""
    S = np.load(os.path.join(EXT, "wbm11/stars.npz")); a, b = [], []
    for l in LISTS:
        p = L11.load(l, S)
        for n in "12": a.append(p["st"]["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10)); b.append(p["st"]["bp_rp" + n])
    a, b = np.concatenate(a), np.concatenate(b); k = np.isfinite(b); e = np.arange(1, 11.2, .2); x = (e[1:] + e[:-1]) / 2; y = np.array([np.median(b[k & (a >= u) & (a < w)]) for u, w in zip(e, e[1:])]); return lambda q: np.interp(q, x, y)


def blend(G1, c1, G2, c2):
    """colour of two stars seen as one"""
    f = lambda a, b: -2.5 * np.log10(10 ** (-.4 * a) + 10 ** (-.4 * b)); R1, R2 = G1 - grp(c1), G2 - grp(c2); return f(R1 + c1, R2 + c2) - f(R1, R2)


def systems(tr, smax=.3):
    """BMS1's selection without its colour window. y = ln(measured mass / formula's mass) of the whole system"""
    t = Table.read(os.path.join(BMS, "data/bms1_dr4_masses.fits")); s = lambda v: "" if v is None or v is np.ma.masked else str(v); k = np.array([B1.dynamical(s(a), "" if s(b) == "--" else s(b)) for a, b in zip(t["combination_method"], t["m1_ref"])]); t = t[k]
    g = lambda c: np.array([np.nan if v is np.ma.masked else float(v) for v in t[c]]); kind = np.array([s(v) for v in t["combination_method"]]); px, ex = g("nss_parallax"), g("nss_parallax_error"); u = np.isfinite(px) & np.isfinite(ex) & (ex > 0); px, ex = np.where(u, px, g("parallax")), np.where(u, ex, g("parallax_error"))
    d = dict(kind=kind, plx=px, eplx=ex, G=g("phot_g_mean_mag"), col=g("bp_rp"), f=g("fluxratio"), m1=g("m1"), m2=g("m2"), s1=.5 * np.log(g("m1_upper") / g("m1_lower")), s2=.5 * np.log(g("m2_upper") / g("m2_lower")), b=g("b")); q = (px > 4) & (px / ex >= 40) & (abs(d["b"]) > 15) & (d["G"] < 17) & np.isfinite(d["col"]) & (d["s1"] <= smax) & (d["s2"] <= smax) & (d["m1"] > 0) & (d["m2"] > 0); d = {a: v[q] for a, v in d.items()}
    d["MG"] = d["G"] + 5 * np.log10(d["plx"] / 100); f = np.where((d["f"] > 0) & (d["f"] <= 1.5), d["f"], np.nan); d["M1"] = d["MG"] + 2.5 * np.log10(1 + f); d["M2"] = d["M1"] - 2.5 * np.log10(f); A, B = mass(d["M1"]), mass(d["M2"]); d["ours"] = A + B; d["MGm"] = (A * d["M1"] + B * d["M2"]) / (A + B); d["e"] = d["col"] - blend(d["M1"], tr(d["M1"]), d["M2"], tr(d["M2"])); d["y"] = np.log((d["m1"] + d["m2"]) / d["ours"]); d["sig"] = np.hypot((d["s1"] + d["s2"]) / 2, .3 * 2.17 * d["eplx"] / d["plx"]); return d


def robust(X, y, sig, n=60):
    """straight-line fit, errors sig plus one common scatter; points beyond 2.5 widths count less"""
    s = .1; w = sig ** -2.
    for _ in range(n):
        v = sig ** 2 + s ** 2; w = 1 / v; b = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); r = y - X @ b
        for _ in range(3): z = abs(r) / np.sqrt(v); h = np.minimum(1, 2.5 / np.maximum(z, 1e-9)); b = np.linalg.solve((X.T * (w * h)) @ X, (X.T * (w * h)) @ y); r = y - X @ b
        x = np.linspace(0, .6, 121); lk = [(np.log(sig ** 2 + q * q) + np.minimum(r ** 2 / (sig ** 2 + q * q), 6.25)).sum() for q in x]; s2 = x[int(np.argmin(lk))]
        if abs(s2 - s) < 1e-3: break
        s = s2
    return b, s


def orbit_fit(d, k, seed=5, nb=400):
    """ln(measured / formula) = level + slope in brightness (from MG 6) + b x excess"""
    k = np.flatnonzero(k & np.isfinite(d["e"] + d["y"] + d["sig"])); X = np.stack([np.ones(len(k)), d["MGm"][k] - 6, np.clip(d["e"][k], -CLIP, CLIP)], 1); y, sg = d["y"][k], d["sig"][k]; b, s = robust(X, y, sg); g = np.random.default_rng(seed); B = []
    for _ in range(nb): i = g.integers(0, len(k), len(k)); B.append(robust(X[i], y[i], sg[i], 6)[0])
    return dict(n=len(k), b=b, err=np.std(B, axis=0, ddof=1), scatter=s)


def both(d, lo=4.5, hi=8.5): return (d["M1"] >= lo) & (d["M2"] >= lo) & (d["M1"] <= hi) & (d["M2"] <= hi)


def pairs(tr, l, S=None):
    """strong pairs' stars: brightness, excess, shares; no speed is returned here"""
    p = L11.load(l, S); st = p["st"]
    for n in "12": p["MG" + n] = st["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10); p["x" + n] = np.clip(st["bp_rp" + n] - tr(p["MG" + n]), -CLIP, CLIP); p["w" + n] = mass(p["MG" + n])
    t = p["w1"] + p["w2"]; p["ex"] = (p["w1"] * p["x1"] + p["w2"] * p["x2"]) / t; p["MGm"] = (p["w1"] * p["MG1"] + p["w2"] * p["MG2"]) / t; return p


def med(X, y, w=None, n=60):
    """middle-line fit"""
    w0 = np.ones(len(y)) if w is None else w; b = np.linalg.lstsq(X * w0[:, None] ** .5, y * w0 ** .5, rcond=None)[0]
    for _ in range(n):
        w = w0 / np.maximum(abs(y - X @ b), .02); c = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); done = np.max(abs(c - b)) < 1e-5; b = c
        if done: break
    return b


def pair_fit(P, y, keep, seed=7, nb=60):
    """middle ln speed of strong pairs on excess/2, (brightness - 6)/2, ln(error / orbital speed), one level per list: the slopes then read as slopes of ln mass"""
    X, Y = [], []
    for i, l in enumerate(P):
        p = P[l]; k = p["strong"] & keep[l] & np.isfinite(p["ex"] + y[l]); lev = np.zeros((k.sum(), len(P))); lev[:, i] = 1; X.append(np.column_stack([p["ex"][k] / 2, (p["MGm"][k] - 6) / 2, np.log(p["ratio"][k]), lev])); Y.append(y[l][k])
    X, Y = np.concatenate(X), np.concatenate(Y); g = np.random.default_rng(seed); b = med(X, Y); B = [med(X, Y, g.exponential(size=len(Y)))[:3] for _ in range(nb)]; return dict(n=len(Y), b=b[:3], err=np.std(B, axis=0, ddof=1))
