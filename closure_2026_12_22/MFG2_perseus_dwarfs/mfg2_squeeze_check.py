#!/usr/bin/env python3
"""MFG2, third check, after the second hand's review (second_hand/REVIEW.md): does the way the paper measures one galaxy's radius make a true L look worse than H?
Own copy of the paper's steps (Saifollahi et al. 2025), written without looking at second_hand/ring2.c's method of drawing: exponential on the sky plus a flat background out to 60 arcsec (20.9 kpc);
background from the outer part; first fit in ten 1 kpc rings; then repeats on 95 per cent resamples inside 3 times the first radius with 6 to 10 rings; median and 68 per cent range; kept if a tenth of the repeats work and the error is below 2 kpc.
Clusters are laid out as an exponential with the half-number radius that the main program itself forecasts for the true world: only the measurement is tested, not the orbits.
LINE, written before the first run: a word may stand only if a true L (true E) gets the same or worse in less than 0.05 of the samples. If H leads a true L by 6 or more in 0.05 or more, L against H is CANNOT TELL on both footings; if a true E looks as bad as the real one in 0.05 or more, E is not STRAINED.
Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled.   python3 -B mfg2_squeeze_check.py FOOT [samples] """
import os, sys, time
os.environ["ERR"] = "table"; sys.dont_write_bytecode = True
import json, numpy as np, mfg2_words as M
foot = sys.argv[1]; ns = int(sys.argv[2]) if len(sys.argv) > 2 else 60; NB = 60; RO = 20.9; B1 = 1.6783469900166605; W = "LEHS"; Re = M.A("Re"); H = np.geomspace(0.15, 20, 60)
d = json.load(open(M.DATA)); y0 = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in M.S]); err = M.errors()
def shape(edges):                                                                                          # share of an exponential of half-number radius H inside each ring
    x = B1 * edges[None] / H[:, None]; c = 1 - (1 + x) * np.exp(-x); return np.diff(c, axis=1)
T10 = shape(np.linspace(0, 10, 11))
def fit(cnt, sh, area, bg):
    """weighted least squares of counts per ring on height x shape + background; cnt [repeat, ring]; best H on the grid with a parabola; nan if at an end or no light"""
    v = np.maximum(cnt, 1.0); z = cnt - bg * area; a = (z / v) @ sh.T; b = (1 / v) @ (sh ** 2).T; g = np.where(a > 0, a * a / np.maximum(b, 1e-30), 0); k = g.argmax(1); ok = (k > 0) & (k < len(H) - 1) & (g.max(1) > 0); k = np.clip(k, 1, len(H) - 2); r = np.arange(len(k)); p, q, s = g[r, k - 1], g[r, k], g[r, k + 1]
    c = p - 2 * q + s; t = np.where(c < 0, 0.5 * (p - s) / np.where(c < 0, c, 1), 0); return np.where(ok, np.exp(np.log(H[k]) + np.clip(t, -.5, .5) * np.log(H[1] / H[0])), np.nan)
def measure(h, lam, bg, rng):
    """one made-up galaxy: radius or nan"""
    n = rng.poisson(lam); r = h / B1 * rng.gamma(2, 1, n); r = np.concatenate([r, RO * np.sqrt(rng.random(rng.poisson(bg * np.pi * RO ** 2)))]); r = r[r < RO]; b = (r > 10).sum() / (np.pi * (RO ** 2 - 100)); e = np.linspace(0, 10, 11)
    r0 = fit(np.histogram(r, e)[0][None].astype(float), T10, np.pi * np.diff(e ** 2), b)[0]
    if not np.isfinite(r0): return np.nan
    E = min(3 * r0, RO); x = r[r < E]; m = len(x)
    if m < 3: return np.nan
    out = []
    for nr in range(6, 11):
        e = np.linspace(0, E, nr + 1); j = np.minimum((x / E * nr).astype(int), nr - 1); q = rng.integers(0, m, (NB // 5, max(int(round(0.95 * m)), 1))); c = np.zeros((NB // 5, nr)); np.add.at(c, (np.arange(NB // 5)[:, None], j[q]), 1.0); out.append(fit(c, shape(e), np.pi * np.diff(e ** 2), b))
    o = np.concatenate(out); o = o[np.isfinite(o)]
    if len(o) < 0.1 * NB: return np.nan
    lo, md, hi = np.percentile(o, (16, 50, 84)); return md if max(hi - md, md - lo) < 2 else np.nan
P = [M.forecast(w, foot, "base") for w in W]
def grade(y): F = M.Fit(y, err); b = [F.best(F.terms(p)) for p in P]; return np.array([q[0] for q in b]), F.surface(), b
t0 = time.time(); v0, s0, b0 = grade(y0); rng = np.random.default_rng(20261222); D = lambda v, a, b: v[..., W.index(b)] - v[..., W.index(a)]
print("== %s, %d samples a case. Real: L-H %+.1f, E-H %+.1f, L-S %+.1f; E alone against a smooth surface %+.1f, L %+.1f" % (foot, ns, D(v0, "L", "H"), D(v0, "E", "H"), D(v0, "L", "S"), v0[1] - s0, v0[0] - s0))
for bg in (0.05,):
    for h in (0.6, 1.0, 1.7, 3.0, 5.0): x = np.array([measure(h, 0.5 * 25, bg, rng) for _ in range(400)]); k = np.isfinite(x); print("   squeeze, 25 clusters, background %.2f: true %.1f kpc read as %.2f (68 per cent %.2f to %.2f), gets a radius %.2f" % ((bg, h, np.median(x[k])) + tuple(np.percentile(x[k], (16, 84))) + (k.mean(),)))
cases = [("L", 0.0), ("L", 0.05), ("L", 0.10), ("E", 0.05), ("H", 0.05)]
for w, bg in cases:
    i = W.index(w)
    for nm in ("own best starts", "1.6 R_e"):
        V, S = [], []
        for _ in range(ns):
            y = np.full(M.n, np.nan); mid, tau = (b0[i][1] @ M.Fit(y0, err).X, M.TAU[b0[i][2]]) if nm[0] == "o" else (np.full(M.n, np.log(1.6)), 0.3)
            for _t in range(40):
                miss = np.flatnonzero(~np.isfinite(y))
                if not len(miss): break
                for g in miss: q = np.clip(mid[g] + tau * rng.normal(), M.QG[0], M.QG[-1]); y[g] = np.log(measure(Re[g] * np.exp(np.interp(q, M.QG, P[i][g])), 0.5 * M.N[g], bg, rng) / Re[g])
            y = np.where(np.isfinite(y), y, np.nanmedian(y)); v, s, _b = grade(y); V.append(v); S.append(v[i] - s)
        V = np.array(V); S = np.array(S)
        print("truth %s, background %.2f, %-15s L-H median %+.1f, H ahead by 6 %.2f, as far as real %.2f | E-H %+.1f, %.2f, %.2f | L-S %+.1f, %.2f, %.2f | %s alone as bad as the real %.2f  [%.0f s]" % ((w, bg, nm) + sum(((np.median(D(V, a, b)), (D(V, a, b) <= -6).mean(), (D(V, a, b) <= D(v0, a, b)).mean()) for a, b in (("L", "H"), ("E", "H"), ("L", "S"))), ()) + (w, (S >= v0[i] - s0).mean(), time.time() - t0)), flush=True)
