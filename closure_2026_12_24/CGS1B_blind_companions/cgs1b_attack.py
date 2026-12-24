#!/usr/bin/env python3
"""CGS1B step 6, after the word: what ordinary mistake could fake or hide the trend? Nothing here counts for the word.
python3 -B cgs1b_attack.py 1|2|3
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import numpy as np, cgs1b_lib as L, cgs1b_forecast as F
from scipy.spatial import cKDTree
END = "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n"; FT = "canonical"
def fitb(h, c, sel=None, more=None, dv=None, s0=None, win=1000., x=None, cell=None):
    i, R, d = c["h"], c["R"], c["dv"] if dv is None else dv; k = np.ones(len(i), bool) if sel is None else sel; i, R, d = i[k], R[k], d[k]; mb = h["mb"][i]; X = h["x"][i] if x is None else x[i]
    f = L.Fit(d, L.law_s(mb, R, FT), X, mb, L.cells(R, mb, X) if cell is None else cell[k], win, 25., more=None if more is None else [m[k] for m in more]); f.i = i; f.ib = f.nb; return f
def boot(fs, N, n=100, seed=4, at=None):
    """the same redraws of hosts for several fits: errors of each b, and of the differences from the first"""
    rng = np.random.default_rng(seed); P = [f.run(tol=1e-5) for f in fs]; at = at or [f.ib for f in fs]; B = np.empty((n, len(fs)))
    for k in range(n):
        w = rng.poisson(1, N).astype(float)
        for j, f in enumerate(fs): B[k, j] = f.run(w[f.i])[at[j]]
    b = np.array([p[a] for p, a in zip(P, at)]); return b, B.std(0), (B - B[:, :1]).std(0)
def show(say, labs, fs, N, **kw):
    b, e, d = boot(fs, N, **kw)
    for l, f, bb, ee, dd in zip(labs, fs, b, e, d): say(f"   {l:62s} n {len(f.i):6d}  b {bb:+.4f} +- {ee:.4f}   away from the first {bb - b[0]:+.4f} +- {dd:.4f}")
def crowd(h, r0=500., r1=2000., dv=700.):
    """galaxies with a star mass above 10^9.5 between r0 and r1 kpc and within dv km/s; against what hosts of like distance and mass have"""
    H, Z, t = L.tables(); v = t.query_ball_point(h["U"], r1 / h["kpc"]); o = np.zeros(len(v))
    for i, j in enumerate(v): j = np.array(j, int); d = np.linalg.norm(Z["u"][j] - h["U"][i], axis=1) * h["kpc"][i]; o[i] = ((d > r0) & (np.abs(Z["cz"][j] - h["v"][i]) < dv) & (Z["lm"][j] > 9.5)).sum()
    return o
def trend(h, y, sel=None):
    """slope of y on x among hosts, own level per 0.2 dex of mass"""
    k = np.ones(len(y), bool) if sel is None else sel; i = np.flatnonzero(k); b = L.inner(h, i, None, y[k]); r = np.random.default_rng(1); e = np.std([L.inner(h, j, None, y[j]) for j in (r.choice(i, len(i)) for _ in range(60))]); return b, e
if __name__ == "__main__":
    part = sys.argv[1]; out = []; say = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a)))); h, c = L.hosts(); i = c["h"]; N = len(h["mb"]); T3 = [(-9, -.15), (-.15, .15), (.15, 9)]; nc = np.bincount(i, minlength=N); has = nc > 0
    if part == "1":
        say("1. plain numbers by gas share (poor, usual, rich), no model"); k = np.abs(c["dv"]) < 400
        for a, b in T3: q = (h["x"][i] > a) & (h["x"][i] <= b); say(f"   x {a:5.2f} to {b:5.2f}: companions {int(q.sum())}; middle |speed| within 400 km/s {np.median(np.abs(c['dv'][q & k])):.1f}, scaled by mass {np.median(np.abs(c['dv'][q & k]) / 10 ** (.25 * (h['mb'][i][q & k] - 10.5))):.1f}; share beyond 500 km/s {np.mean(np.abs(c['dv'][q]) > 500):.3f}; mean mass {h['mb'][i][q].mean():.2f}, distance {np.median(h['D'][i][q]):.0f} Mpc, across {np.median(c['R'][q]):.0f} kpc, {np.median(c['am'][q]):.1f} arcmin; in DESI {np.mean((c['bits'][q] & 10) > 0):.3f}")
        f = fitb(h, c); p = f.run(tol=1e-5); fl = 1 / (1 + np.exp(-p[f.nb + 1:])).reshape(3, 4, 3); fc = 1 / (1 + np.exp(-p[f.nb + 1:]))[f.c]; g = np.digitize(h["x"][i], (-.15, .15)); say("   floor share by gas share:", [round(float(fc[g == j].mean()), 3) for j in range(3)], "; outer ring alone", [round(float(fc[(g == j) & (c["R"] > 150)].mean()), 3) for j in range(3)])
        say("2. hydrogen of neighbours in the beam"); a = c["am"]; base = fitb(h, c); show(say, ["all, beyond 3 arcmin", "3 to 4 arcmin", "4 to 5.5 arcmin", "beyond 5.5 arcmin", "beyond 4 arcmin"], [base, fitb(h, c, a < 4), fitb(h, c, (a >= 4) & (a < 5.5)), fitb(h, c, a >= 5.5), fitb(h, c, a >= 4)], N)
        H, Z, t = L.tables(); v = t.query_ball_point(h["U"], 4 * 60 * L.AS); m3, m4 = np.zeros(N, bool), np.zeros(N, bool)
        for j, q in enumerate(v): q = np.array(q, int); d = np.linalg.norm(Z["u"][q] - h["U"][j], axis=1) / L.AS / 60; w = (np.abs(Z["cz"][q] - h["v"][j]) < 500) & (d > max(.2, .6 * np.nan_to_num(h["a_d26"][j]))); m3[j] = (w & (d < 3)).any(); m4[j] = w.any()
        say(f"   hosts with companions that have another galaxy of like redshift inside 3 arcmin {m3[has].mean():.3f}; by gas share", [round(float(m3[has & (h['x'] > a_) & (h['x'] <= b_)].mean()), 3) for a_, b_ in T3]); show(say, ["all", "hosts with no other galaxy inside 3 arcmin", "hosts with none inside 4 arcmin (their companions lie beyond 4)", "hosts with one or more inside 3 arcmin"], [base, fitb(h, c, ~m3[i]), fitb(h, c, ~m4[i]), fitb(h, c, m3[i])], N)
        say("   speeds of the 3 to 4 arcmin companions, middle |speed| within 400 km/s by gas share:", [round(float(np.median(np.abs(c['dv'][k & (a < 4) & (h['x'][i] > p_) & (h['x'][i] <= q_)]))), 1) for p_, q_ in T3], "beyond 4:", [round(float(np.median(np.abs(c['dv'][k & (a >= 4) & (h['x'][i] > p_) & (h['x'][i] <= q_)]))), 1) for p_, q_ in T3])
        say("3. the ends of x"); show(say, ["all", "|x| below 0.8", "|x| below 0.5", "x above -0.6"], [base] + [fitb(h, c, k_) for k_ in (np.abs(h["x"][i]) < .8, np.abs(h["x"][i]) < .5, h["x"][i] > -.6)], N)
    if part == "2":
        base = fitb(h, c); lD = np.log10(h["D"][i] / 130); de = ((c["bits"] & 10) > 0) * 1.; gr = h["a_g"] - h["a_r"] - 1.049 * h["a_ebv"]; ok = np.isfinite(gr); gr = np.where(ok, gr, .6); cr = crowd(h); m = np.clip(((h["mb"] - 9.7) / .2).astype(int), 0, 7); cl = np.log10(1 + cr)
        # what hosts of that mass and distance usually have
        A = np.array([(m == j) * 1. for j in range(8)] + [h["D"] / 100, (h["D"] / 100) ** 2]).T; dc = cl - A @ np.linalg.lstsq(A, cl, rcond=None)[0]; cd = gr - A[:, :8] @ np.linalg.lstsq(A[:, :8], gr, rcond=None)[0]
        say("4. what goes with x among lone hosts of equal ordinary mass (slope on x)")
        for l, y in (("log distance", np.log10(h["D"])), ("log(1 + galaxies at 0.5 to 2 Mpc), distance taken out", dc), ("colour g - r", gr), ("companions per host", nc * 1.), ("hosts with an optical redshift", h["opt"] * 1.)): say("   %-56s %+.4f +- %.4f" % ((l,) + trend(h, y)))
        dx = lambda y: y[i] - y[i].mean(); g1 = fitb(h, c, more=[dx(dc)]); g2 = fitb(h, c, more=[dx(cd)]); show(say, ["all", "with a slope on log distance of the host", "with a slope on DESI or not", "with a slope on the crowd at 0.5 to 2 Mpc", "with a slope on colour", "with all four"], [base, fitb(h, c, more=[lD]), fitb(h, c, more=[de]), g1, g2, fitb(h, c, more=[lD, de, dx(dc), dx(cd)])], N)
        for l, g in (("crowd", g1), ("colour", g2)): b, e, _ = boot([g], N, at=[g.ib + 1]); say(f"   slope of log speed on {l}, x beside it: {b[0]:+.4f} +- {e[0]:.4f}")
        lo = dc[i] < np.median(dc[i]); show(say, ["hosts in emptier places (half)", "hosts in fuller places (half)"], [fitb(h, c, lo), fitb(h, c, ~lo)], N)
        say("5. loneliness made stricter"); r = []
        for kw in (dict(lone=500.), dict(lone=700.), dict(lone=1000.), dict(lone=1500.), dict(lone=1000., margin=.3), dict(lone=1000., margin=.8)):
            hh, cc = L.hosts(**kw); f = fitb(hh, cc); b, e, _ = boot([f], len(hh["mb"]), n=80); say(f"   {str(kw):40s} n {len(cc['h']):6d} b {b[0]:+.4f} +- {e[0]:.4f}")
        say("6. unseen heavy neighbours: hosts with a galaxy of unknown star mass within 500 kpc and 1,000 km/s that lies outside DESI"); H, Z, t = L.tables(); v = t.query_ball_point(h["U"], 500. / h["kpc"]); un = np.zeros(N, bool)
        for j, q in enumerate(v): q = np.array(q, int); un[j] = ((np.abs(Z["cz"][q] - h["v"][j]) < 1000) & ~np.isfinite(Z["lm"][q]) & ((Z["bits"][q] & 10) == 0)).any()
        say(f"   share {un[has].mean():.3f}"); show(say, ["all", "hosts without such a galaxy"], [base, fitb(h, c, ~un[i])], N)
    if part == "3":
        base = fitb(h, c); say("7. the floor"); mb, R, x = h["mb"][i], c["R"], h["x"][i]; same = L.cells(R, mb, x * 0); show(say, ["floor share free by ring, mass and gas share (base)", "floor share free by ring and mass only", "one per ring", "window 700", "window 500", "window 400"], [base, fitb(h, c, cell=same), fitb(h, c, cell=np.digitize(R, (80., 150.)))] + [fitb(h, c, np.abs(c["dv"]) < w, win=w) for w in (700., 500., 400.)], N)
        hh, cc = L.hosts(win=3000., lonedv=1000.); far = np.abs(cc["dv"]) > 1000; o = []
        for a, b in T3: q = (hh["x"] > a) & (hh["x"] <= b); mm = q[cc["h"]]; o.append((round(float((mm & far).sum() / 4000 * 2000 / (mm & ~far).sum()), 3)))
        say("   strangers expected inside 1,000 km/s from those at 1,000 to 3,000, as a share of the companions, by gas share:", o)
        say("8. speeds against halos: level of the read width over the forecast width"); D = F.density(L.hosts(lo=7.5, hi=12.5)[0]); T = F.truth(h, D, .12); p = base.run(); a_ = 10 ** (base.X[:, :base.nb] @ p[:base.nb]) * np.sqrt(base.s02)
        for m_ in F.MODELS: w = F.width(m_, h, i, R, FT, T); say(f"   {m_:9s} read / forecast " + ", ".join(f"{np.median((a_ / w)[(mb >= q) & (mb < q + .4)]):.2f}" for q in (9.7, 10.1, 10.5, 10.9)) + "  (ordinary mass 9.7 to 11.3 in steps of 0.4)")
        say("9. star masses wrong with colour or gas share: what must be wrong to fake b = -0.051 if the law on ordinary matter is right")
        ms, lg = h["msS"], h["lgas"]; s0 = np.log10(L.law_s(mb, R, FT)); base_ = L.inner(h, i, R, s0)
        for t_ in (-.1, -.2, -.3, -.4): u = ms + t_ * h["x"]; y = np.log10(L.law_s(np.log10(10 ** u + 10 ** lg)[i], R, FT)); say(f"   true star mass = listed {t_:+.1f} x (dex per unit of x): the law's slope {L.inner(h, i, R, y):+.4f}")
        gr = h["a_g"] - h["a_r"] - 1.049 * h["a_ebv"]; gr = np.where(np.isfinite(gr), gr, .6)
        for t_ in (.3, .6, 1.): u = ms + t_ * (gr - .6); y = np.log10(L.law_s(np.log10(10 ** u + 10 ** lg)[i], R, FT)); say(f"   star mass per light steeper with colour by {t_:.1f} dex per mag: the law's slope {L.inner(h, i, R, y):+.4f}")
    open(os.path.join(L.HERE, f"cgs1b_attack_{part}.out"), "w").write("\n".join(out) + END)
