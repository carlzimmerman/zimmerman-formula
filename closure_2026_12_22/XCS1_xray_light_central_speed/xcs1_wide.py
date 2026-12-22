#!/usr/bin/env python3
"""XCS1 amendment A1 (AMENDMENT_A1.md): the same question with ATLAS3D's speeds added. python3 -W ignore -B xcs1_wide.py count | plant <c> | shuffle | real -> xcs1_wide_<mode>.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, re, sys, numpy as np
from xcs1 import data, design, fit, LINE, REPO, HERE
import xcs1
N = lambda s: re.sub(r"([A-Z]+)0*(\d+)", r"\1\2", re.sub(r"\s+", "", s.upper())); O = []
def P(s): print(s, flush=True); O.append(s)
def wide():
    """adds: a3 (speed from ATLAS3D), old (one of XCS1's 46), LK and D3 (ATLAS3D), virgo"""
    d = data(); T = {}; pos = {}
    for l in open(os.path.join(REPO, "real_research", "data", "atlas3d_fj_table.tsv")):
        f = l.rstrip("\n").split("\t")
        if not l.startswith("#") and f[0] != "name": T[N(f[0])] = f
    for l in open(os.path.join(REPO, "_external_data", "atlas3d_emsellem11", "tableb1.tsv")):
        f = l.rstrip("\n").split("\t")
        if not l.startswith("#") and len(f) >= 17 and f[0].strip().isdigit(): pos[N(f[1])] = (float(f[15]), float(f[16]))
    n = len(d["name"]); s, D3, K, vg, sep = (np.full(n, np.nan) for _ in range(5))
    for i, m in enumerate(d["name"]):
        f = T.get(N(m))
        if f: s[i], D3[i], K[i], vg[i] = 10 ** float(f[1]), float(f[10]), float(f[11]), float(f[12]); p = pos.get(N(m)); sep[i] = 3600 * np.hypot((p[0] - d["ra"][i]) * np.cos(np.radians(p[1])), p[1] - d["de"][i]) if p else np.nan
    d["old"] = np.isfinite(d["v"]); d["v0"] = d["v"]; d["a3"] = np.isfinite(s); d["s3"] = s; d["sep"] = sep; d["v"] = np.where(d["a3"], s, d["v0"]); d["D3"] = D3; d["LK"] = .4 * (3.28 - K); d["virgo"] = vg == 1; return d
if __name__ == "__main__":
    mode = sys.argv[1]; d = wide(); g = np.isfinite(d["v"]) & np.isfinite(d["LB"]) & np.isfinite(d["LX"]); LB, v, y, lim, old, a3 = (d[k][g] for k in ("LB", "v", "LX", "lim", "old", "a3")); X = design(LB, v); al = np.ones(g.sum(), bool)
    if mode == "count":
        P(f"galaxies with a speed {g.sum()}, X-ray detections {(~lim).sum()}, upper limits {lim.sum()}; speeds from ATLAS3D {a3.sum()}; already in XCS1's 46: {old.sum()}; new {(~old).sum()} ({(~lim & ~old).sum()} detected)")
        b = d["a3"] & d["old"]; q = np.log10(d["s3"][b] / d["v0"][b]); P(f"both speeds: {b.sum()}, log ratio ATLAS3D over the other: median {np.median(q):+.3f}, scatter {np.std(q):.3f}; largest offset in position of a name match {np.nanmax(d['sep']):.0f} arcsec, over 60 arcsec: {[str(x) for x in d['name'][d['sep'] > 60]]}"); lv = np.log10(v); r = lv - np.polyval(np.polyfit(LB, lv, 1), LB); P(f"log L_B {LB.min():.2f} to {LB.max():.2f}; log v tied to it by {np.corrcoef(LB, lv)[0, 1]:.2f}, scatter left {r.std():.3f} dex; log distance new over old source: median {np.nanmedian(np.log10(d['D3'][g] / d['D'][g])):+.3f}, scatter {np.nanstd(np.log10(d['D3'][g] / d['D'][g])):.3f}")
    if mode == "plant":
        c = float(sys.argv[2]); rng = np.random.default_rng(int(10 * c) + 11); C, E, W = [], [], []
        for _ in range(100):
            t = 40.4 + 2.2 * X[:, 1] + c * X[:, 2] + rng.normal(0, .75, len(y)); f = np.where(lim, y, np.minimum(y, t)); l = t < f; r = xcs1.run(X, np.where(l, f, t), l, 40, rng); C.append(r[0][2]); E.append(r[1]); W.append(xcs1.word(r[0][2], r[1]))
        C, E = np.array(C), np.array(E); cv = np.mean(np.abs(C - c) < E); sh = {x: round(W.count(x) / len(W), 2) for x in sorted(set(W))}; P(f"planted c {c:.1f}, scatter 0.75: back {C.mean():.2f}, scatter {C.std():.2f}, error {E.mean():.2f} (factor {xcs1.WIDE}), covers {cv:.2f}: {'PASS' if abs(C.mean() - c) < .5 and .55 <= cv <= .8 else 'FAIL'}; words {sh}")
    if mode == "shuffle":
        rng = np.random.default_rng(3); lv = np.log10(v); pf = np.polyfit(LB, lv, 1); rs = lv - np.polyval(pf, LB); C = [fit(design(LB, 10 ** (np.polyval(pf, LB) + rng.permutation(rs))), y, lim)[2] for _ in range(200)]; m, e = np.mean(C), np.std(C) / 200 ** .5; P(f"speed beyond its trend with starlight shuffled: mean c {m:+.3f} +- {e:.3f} (one shuffle scatters by {np.std(C):.2f}): {'PASS' if abs(m) < 3 * e else 'FAIL'}")
    if mode == "real":
        rng = np.random.default_rng(1); P(f"XCS1 A1 real: {g.sum()} galaxies, {(~lim).sum()} detected, {lim.sum()} upper limits, {(~old).sum()} not in the first 46; line c = {LINE:.2f}; errors times {xcs1.WIDE}. kappa = 1/2, 5.41 and L* FITTED"); c, e, q = xcs1.run(X, y, lim, 1000, rng); w = xcs1.word(c[2], e); P(f"c = {c[2]:.2f} +- {e:.2f} (95 per cent of draws {q[0]:.2f} to {q[1]:.2f}); with starlight b = {c[1]:.2f}; scatter {c[3]:.2f} dex -> WORD: {w}"); fr = []
        gas = 10 ** y - 10 ** (29.5 + LB); lg = lim | (gas < .1 * 10 ** y); yg = np.where(lim, y, np.log10(np.maximum(gas, .1 * 10 ** y))); ix = np.arange(len(y)); lo = [abs(fit(X[ix != k], y[ix != k], lim[ix != k])[2] - c[2]) for k in ix]; k0 = int(np.argmax(lo)); sd = d["sdss"][g] & ~a3; vg = d["virgo"][g]; D3, Do, K = d["D3"][g], d["D"][g], d["LK"][g]; yk = y + 2 * np.log10(np.where(a3, D3, Do) / Do)
        for nm, s, Xr, yr, lr in (("the 94 new galaxies alone", ~old, X, y, lim), ("Virgo cluster left out", ~vg, X, y, lim), ("ATLAS3D speeds only", a3, X, y, lim), ("near infrared starlight, ATLAS3D distances", a3, design(np.where(a3, K, 0) - .4, v), yk, lim), ("detections only", ~lim, X, y, lim), ("ordinary X-ray stars taken off", al, X, yg, lg), ("a term in log distance", al, design(LB, v, np.log10(Do) - 1.5), y, lim), ("log L_X above 42.5 left out", y < 42.5, X, y, lim), ("type -3 and earlier", d["T"][g] <= -3, X, y, lim), ("log L_B above 10.0", LB > 10., X, y, lim), ("SDSS speeds only", sd, X, y, lim), (f"without {d['name'][g][k0]}, which moves c most", ix != k0, X, y, lim)):
            a, b, _ = xcs1.run(Xr[s], yr[s], lr[s], 300, rng); x = xcs1.word(a[2], b); fr += [nm] if x != w else []; P(f"    {nm}: n {s.sum()} ({(~lr[s]).sum()} detected), c {a[2]:.2f} +- {b:.2f} -> {x}")
        P(f"FRAGILE: {fr or 'no'}")
    open(os.path.join(HERE, f"xcs1_wide_{'_'.join(sys.argv[1:])}.out"), "w").write("\n".join(O) + "\n")
