#!/usr/bin/env python3
"""OST1, written AFTER the run and after the independent repeat disagreed: python3 -B ost1_why.py. Writes ost1_why.json / .out.
The rules do not say how the points are weighted while a galaxy's star mass is fitted. My program (committed before any real step was seen) adds 4 per cent to every speed error there; the repeat uses the listed errors bare.
W1 the real galaxies with both and in between. W2 made-up samples with a known width: which weighting gives it back, and how often does each call an ordinary Milky Way UNUSUAL? W3 galaxies by the size of their errors.
Information only. Adopts nothing; kappa = 1/2 FITTED; not theory closed."""
import sys, math; sys.dont_write_bytecode = True
import numpy as np
import ost1 as T
from scipy.stats import norm
say, R = T.O.Out(), {}; TT = T.table(); G = T.keep(TT); mw = T.milky(); SOFTS = (0.0, 0.01, 0.02, 0.04, 0.08); rng = np.random.default_rng(7)
say("OST1, why the repeat disagrees (post hoc)\nW1: error added to every point while the star mass is fitted; the word that follows")
for ft in T.FT:
    for s in SOFTS:
        T.SOFT = s; o = T.sample(G, T.A0[ft]); m = T.step(mw, T.A0[ft], T.XMW); g = T.grade(o, m); f = np.log([q[3] for q in o]) / (0.11 * T.LN10); R[f"W1 {ft} {s}"] = dict(g, beyond3=int((abs(f) > 2.95).sum()), beyond2=int((abs(f) > 2).sum()))
        say(f"  [{ft}] {100 * s:.0f} per cent: {g['word']}{' CONTESTED' if g['contested'] else ''}, p {g['p']:.3f}; width {g['sigma']:.4f}; Milky Way {g['S_mw']:+.4f} (star mass x{g['star_mw']:.2f}); star masses beyond 2 / 3 errors of their prior: {R[f'W1 {ft} {s}']['beyond2']} / {R[f'W1 {ft} {s}']['beyond3']} of {len(o)} (about 2 / 0 expected)")
a0 = T.A0["canonical"]
def made(g, kind, w):
    h = dict(g); m = T.lnmod(g, math.exp(rng.normal(0, g["ss"])), a0); x = g["r"] / ((4.5 * g["Rd"]) if "Cl" not in g else T.XMW)
    if not np.all(np.isfinite(m[(x >= T.SI[0]) & (x <= T.SO[1])])): return None
    if kind == "step": e = np.where(x > 1, rng.normal(0, w), 0.0)
    else: l = np.log(g["r"]); e = np.linalg.cholesky(w * w * np.exp(-np.abs(l[:, None] - l[None]) / 1.0) + 1e-10 * np.eye(len(l))) @ rng.normal(size=len(l))
    y = np.nan_to_num(m) + rng.normal(0, 1) * g["sq"] + e; n = np.linalg.cholesky(g["Cl"]) @ rng.normal(size=len(y)) if "Cl" in g else rng.normal(size=len(y)) * np.minimum(g["eV"] / g["V"], 0.5)
    h["V"] = np.exp(y + n); h["eV"] = g["eV"] * h["V"] / g["V"]; return h
say("\nW2: made-up samples in which the Milky Way is one more ordinary galaxy (60 samples each). Width found, and how often it is called UNUSUAL or worse (should be 5 in 100)")
for kind, w, lab in (("step", 0.035, "a sudden step of width 0.035"), ("gp", 0.06, "misfits that drift along the curve")):
    true, res = [], {s: [] for s in SOFTS}
    for i in range(60):
        hs = [h for h in (made(g, kind, w) for g in G) if h]; mm = [made(mw, kind, w) for _ in range(6)]
        for s in (0.0, 0.04):
            T.SOFT = s; o = T.sample(hs, a0); res[s].append([T.grade(o, T.step(h, a0, T.XMW)) for h in mm])
    for s in (0.0, 0.04):
        sg = np.mean([r[0]["sigma"] for r in res[s]]); bad = np.mean([q["p"] < 0.05 for r in res[s] for q in r]); sm = np.std([q["S_mw"] for r in res[s] for q in r]); R[f"W2 {kind} {s}"] = dict(planted=w, width=sg, called_unusual=bad, milky_way_rms=sm); say(f"  {lab}, {100 * s:.0f} per cent added: width of the other galaxies {sg:.4f}, scatter of made-up Milky Ways {sm:.4f}; called UNUSUAL or worse {100 * bad:.0f} in 100")
say("\nW3: galaxies by the size of their error, 4 per cent added")
T.SOFT = 0.04
for ft in T.FT:
    o = T.sample(G, T.A0[ft]); m = T.step(mw, T.A0[ft], T.XMW)
    for lo, hi in ((0, 0.015), (0.015, 0.03), (0.03, 1)):
        q = [t for t in o if lo <= t[2] < hi]; g = T.grade(q, m); R[f"W3 {ft} {lo}"] = g; say(f"  [{ft}] errors {lo} to {hi}: {len(q)} galaxies, width {g['sigma']:.3f} ({g['sigma_range'][0]:.3f} to {g['sigma_range'][1]:.3f}), raw rms {g['rms']:.3f}, p {g['p']:.3f} {g['word']}")
    S = np.array([t[1] for t in o]); E = np.array([t[2] for t in o]); jk = [T.grade([t for t in o if t[0] != n], m)["p"] for n in (q[0] for q in o)]; i = int(np.argmin(jk)); R[f"W3 {ft} drop"] = dict(lowest_p=min(jk), galaxy=o[i][0]); say(f"  [{ft}] leaving out any one galaxy: lowest p {min(jk):.3f} (without {o[i][0]}); steps of 0.04 or more in size: {int((abs(S) >= 0.04).sum())} of {len(S)}; by name: " + ", ".join(f"{t[0]} {t[1]:+.3f}+-{t[2]:.3f}" for t in sorted(o, key=lambda t: -abs(t[1]))[:14]))
T.save(R, say, "ost1_why")
