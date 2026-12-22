#!/usr/bin/env python3
"""RIP1, after the fact (written after rip1.out was read; gives no word): why is t low?
  python3 -B rip1_after.py sharp|round|round2|noise|odds|split
sharp: only points whose true resolution is at most a quarter of a disc length (S), or curves corrected by their authors (C), from SHO38's BEAM_TABLE.tsv
round: the extra pull's ripples taken from form B's round held cloud (matter inside each radius) in place of the local law's
noise: other noise held fixed instead of fitted
odds: 60 made-up samples per truth with the noise and the damping the real curves showed: how often is t as low (or as high) as measured?
round2: as round, with the second reader's properly smooth masses inside each radius (BLIND/enclosed_mass.json); round took part of the mass from the gas's own rippled pull and is not to be used
split: the second reader's objection, own program: ripples of the stars and of everything else each with their own damping"""
import sys, os, csv, math; sys.dont_write_bytecode = True
import numpy as np, rip1 as T
part = sys.argv[1]; say, R = T.Out(), {}; S = T.sparc(); BT = os.path.join(T.LANES, os.pardir, "closure_2026_12_21", "SHO_shutoff_swing", "SHO38_real_beams", "BEAM_TABLE.tsv"); B = {}
for r in csv.DictReader(open(BT), delimiter="\t"): B.setdefault(r["galaxy"], []).append((float(r["r_from"]), float(r["r_to"]), float(r["disc_length"]), r["class"]))
def cls(g):   # class of every point; radii of the table are in arcsec, disc_length in arcsec
    s = g["x"] * B[g["n"]][0][2] if g["n"] in B else None; c = np.array(["X"] * len(g["x"]))
    if s is not None:
        for a, b, _, k in B[g["n"]]: c[(s >= a) & (s < b * 1.0001)] = k
    return c
def cut(want):
    out = []
    for g in S:
        k = np.isin(cls(g), list(want))
        if k.sum() >= 6: out.append(dict(g, **{q: g[q][k] for q in ("x", "r", "V", "e", "st", "gs")}))
    return out
def roundcloud(g, a0):
    """ln V with form B's round held cloud, matter inside each radius from the listed starlight and the gas's own pull (never falling outward)"""
    d = np.loadtxt(os.path.join(T.DATA, "sparc_data", g["n"] + "_rotmod.dat"), ndmin=2); d = d[(d[:, 1] > 0) & (d[:, 0] > 0)]; r = d[:, 0]; u = np.linspace(0, r[-1], 4000); sb = np.exp(np.interp(u, r, np.log(np.maximum(d[:, 6], 1e-3)))); m = np.concatenate([[0], np.cumsum(2 * np.pi * 0.5 * (u[1:] * sb[1:] + u[:-1] * sb[:-1]) * np.diff(u))]) * 1e6 * 0.5
    M = np.interp(r, u, m) + 0.7 * d[:, 5] ** 2 * r / T.G + np.maximum.accumulate(np.maximum(d[:, 3] * abs(d[:, 3]) * r / T.G, 0)); b = np.maximum(g["st"] + g["gs"], 1e-3); mr = M * T.G / r; return 0.5 * np.log(b + T.law(mr, r, a0) - mr)
if part == "round2":
    MB = T.json.load(open(os.path.join(T.HERE, "BLIND", "enclosed_mass.json")))
    def roundcloud(g, a0): m = MB[g["n"]]; b = np.maximum(g["st"] + g["gs"], 1e-3); mr = np.interp(g["r"], m["r"], m["M"]) * T.G / g["r"]; return 0.5 * np.log(b + T.law(np.maximum(mr, 1e-3), g["r"], a0) - mr)
for ft, a0 in T.A0.items():
    o = T.Opt(); R[ft] = {}; say(f"[{ft}]")
    if part == "sharp":
        for n, w in (("sharp points only", "S"), ("corrected curves only", "C"), ("sharp and corrected", "SC"), ("not corrected or not stated", "UX")): v = T.measure(T.prepare(cut(w), a0, o)); R[ft][n] = v; say(f"  {n:30s} {T.line(v)}")
    if part in ("round", "round2"):
        P = T.prepare(S, a0, o); D = {g["n"]: g for g in S}; Q = []
        for p in P: E = roundcloud(D[p["n"]], a0)[p["k"]] - T.curves(D[p["n"]], a0, o)[0][p["k"]]; Q.append(dict(p, E=E, dE=0 * p["dE"], gE=0 * p["gE"]))
        say(f"  no noise, read by the frozen fit: this round cloud gives t {T.bare(P, [p['S'] + q['E'] for p, q in zip(P, Q)])[0]:+.2f} on the scale where the local law is 1")
        ok = [i for i, q in enumerate(Q) if np.all(np.isfinite(q["E"]))]; v = T.measure([Q[i] for i in ok]); R[ft]["round"] = v; say(f"  round held cloud (t = 1) or smooth cloud (t = 0), {len(ok)} galaxies: {T.line(v)}")
        h = [math.log(z) for z in v["noise"]]; F = lambda U: T.fit(U, hyper=h, fix="local")[1]; c = dict(local=F([P[i] for i in ok]), round=F([Q[i] for i in ok]), smooth=T.fit([P[i] for i in ok], hyper=h, fix="smooth")[1]); R[ft]["compare"] = c; say(f"  one free number each, same noise, -2 ln L above the best: " + ", ".join(f"{k} {x - min(c.values()):+.1f}" for k, x in c.items()))
    if part == "noise":
        P = T.prepare(S, a0, o)
        for n, h in (("white 0.02 only", (0.02, 0.0002, 0.6)), ("shared 0.03 over 0.6", (0.01, 0.03, 0.6)), ("shared 0.03 over 0.2", (0.01, 0.03, 0.2)), ("shared 0.05 over 2", (0.005, 0.05, 2.0))): v = T.measure(P, hyper=[math.log(z) for z in h]); R[ft][n] = v; say(f"  {n:30s} {T.line(v)}")
    if part == "odds":
        P = T.prepare(S, a0, o); m = T.json.load(open(os.path.join(T.HERE, "rip1.json")))[ft]["main"]; rng = np.random.default_rng(11); h = [math.log(z) for z in m["noise"]]
        for tr, q in (("local", m["q_local"]), ("smooth", m["q_smooth"])):
            t = []
            for _ in range(60): v, _c = T.fit(P, T.fake(P, rng, tr, q, noise=m["noise"]), hyper=h); t.append(v[1] / v[0])
            t = np.array(t); R[ft][tr] = t.tolist(); say(f"  truth {tr:6s} damping {q:.2f}: t {np.median(t):+.2f}, spread {t.std():.2f}; as low as the measured {m['t']:+.2f} or lower {np.mean(t <= m['t']):.2f}, as high or higher {np.mean(t >= m['t']):.2f}")
    if part == "split":
        P = T.prepare(S, a0, o); D = {g["n"]: g for g in S}; m = T.json.load(open(os.path.join(T.HERE, "rip1.json")))[ft]["main"]; h = m["noise"]; W = []
        for p in P:   # the same curves with the stars' pull replaced by its own parabola in ln r: only the gas's ripples (and the smooth rest) are left
            g = D[p["n"]]; k = g["x"] >= o.xmin * 0.9; l = np.log(g["r"]); st = g["st"].copy(); st[k] = np.exp(np.polyval(np.polyfit(l[k], np.log(np.maximum(st[k], 1e-3)), 2), l[k])); z, e = T.curves(dict(g, st=st), a0, o); W.append((z[p["k"]] - z[p["k"]].mean(), e[p["k"]]))
        def mix(p, w, bs, bg):   # one galaxy with its star ripples scaled by bs, the rest by bg
            return dict(p, S=bs * (p["S"] - w[0]) + bg * w[0], E=bs * (p["E"] - w[1]) + bg * w[1], dS=bs * p["dS"], dE=bs * p["dE"], gS=bg * p["gS"], gE=bg * p["gE"])
        def L(v, Y=None, each=False): z = [T.one(mix(p, w, v[0], v[1]), 1.0, v[2], *h, None if Y is None else Y[i]) for i, (p, w) in enumerate(zip(P, W))]; return np.array(z) if each else sum(z)
        def best(Y=None, t=None): x0 = [0.6, 0.8] + ([0.3] if t is None else []); up = (lambda v: list(v)) if t is None else (lambda v: [v[0], v[1], t]); r = T.minimize(lambda v: L(up(v), Y), x0, method="Nelder-Mead", options=dict(initial_simplex=np.vstack([x0, np.array(x0) + 0.2 * np.eye(len(x0))]), xatol=3e-3, fatol=2e-2, maxiter=400)); return np.array(up(r.x)), float(r.fun)
        def err(v): q = 0.05; I = np.eye(3) * q; gr = np.stack([(L(v + d, each=True) - L(v - d, each=True)) / (2 * q) for d in I], 1); c = L(v); H = np.array([[(L(v + a + b) - L(v + a - b) - L(v - a + b) + L(v - a - b)) / (4 * q * q) for b in I] for a in I]); Hi = np.linalg.inv(H); return np.sqrt(np.diag(Hi @ (gr.T @ gr) @ Hi))
        v, c = best(); e = err(v); one = T.fit(P, hyper=[math.log(z) for z in h])[1]; c0, c1 = best(t=0.0)[1], best(t=1.0)[1]; rng = np.random.default_rng(17); chk = {}
        for t in (0.0, 1.0):
            z = [best([q["S"] + t * q["E"] + np.linalg.cholesky(np.diag(p["e"] ** 2 + h[0] ** 2) + h[1] ** 2 * np.exp(-p["D"] / h[2])) @ rng.normal(size=len(p["y"])) for q, p in ((mix(p, w, v[0], v[1]), p) for p, w in zip(P, W))])[0][2] for _ in range(8)]; chk[t] = z
        R[ft] = dict(stars=v[0], rest=v[1], t=v[2], err=e.tolist(), better_than_one_damping=one - c, smooth_above_best=c0 - c, law_above_best=c1 - c, check={str(k): z for k, z in chk.items()}); say(f"  stars {v[0]:.2f} +- {e[0]:.2f}, rest {v[1]:.2f} +- {e[1]:.2f}, t {v[2]:+.2f} +- {e[2]:.2f}; better than one damping by {one - c:.1f} in -2 ln L; smooth cloud {c0 - c:.1f} and local law {c1 - c:.1f} above the best; made-up truths 0 and 1 come back as {np.mean(chk[0.0]):+.2f} (spread {np.std(chk[0.0]):.2f}) and {np.mean(chk[1.0]):+.2f} (spread {np.std(chk[1.0]):.2f})")
T.save(R, say, "rip1_after_" + part)
