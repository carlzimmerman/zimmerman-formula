#!/usr/bin/env python3
"""MFG2 second hand: the few settings of orbit2.c from MFG1's and SSC1's live wake runs (the truth), and halving times beside them. Writes calibration2.json. Information only."""
import glob, json, os, itertools, sys
import numpy as np
from galaxy2 import *
def load():
    U = []
    for f in sorted(glob.glob(os.path.join(H, "..", "..", "MFG1_many_faint_galaxies", "runs", "*.json")) + glob.glob(os.path.join(H, "..", "..", "SSC1_sinking_star_clusters", "runs", "*.json"))):
        q = json.load(open(f)); L = np.array(q["log"], dtype=float) if "masses" not in q else None
        if L is None or q["mc"] <= 1 or L[-1, 0] < 2 or q["world"] not in "LHS": continue
        ms, Re, ns = q.get("ms", 1.2e8), q.get("re", 1.9), q.get("ns", 0.61); t = np.linspace(L[-1, 0] / 40, L[-1, 0], 40); w = L[-1, 0] / 60
        U.append(dict(q=q, name=os.path.basename(f)[:-5], w=q["world"], Re=Re, t=t, R=np.array([L[abs(L[:, 0] - x) <= w, 3].mean() for x in t]) / Re, G=Galaxy(q["world"], q["foot"], ms, Re, ns, halocut=(7 * Re / 1.9 if q["world"] == "H" else None)), soft=0.7 * 2 * q["half"] / q["n"], cell=2 * q["half"] / q["n"] / Re))
    return U
def track(u, cal):
    q, g = u["q"], u["G"]; r0 = q["r0"]; vc = np.sqrt(np.interp(r0, R, g.g * R)); mk = np.linspace(u["t"][0] / 4, u["t"][-1], 160); p = g.par(cal, soft=u["soft"]); o = g.go(p, np.array([r0]), 0.0, r0 * vc * np.sqrt(1 - q["ecc"]), q["mc"], mk, nth=1)[0] / u["Re"]; w = u["t"][-1] / 60; return np.array([o[abs(mk - x) <= w * 1.01].mean() for x in u["t"]])
def half(t, y, y0):
    b = y < y0 / 2
    if not b.any(): return np.nan
    k = int(np.argmax(b)); return t[k] if k == 0 else t[k - 1] + (t[k] - t[k - 1]) * (y[k - 1] - y0 / 2) / (y[k - 1] - y[k])
cost = lambda U, cal: np.mean([np.mean((np.log(np.maximum(track(u, cal), 0.06)) - np.log(np.maximum(u["R"], 0.06))) ** 2) for u in U])
if __name__ == "__main__":
    U = load(); cal = {}; print(len(U), "runs", {w: sum(u["w"] == w for u in U) for w in "LHS"})
    for w in "LHS":
        V = [u for u in U if u["w"] == w]; G_ = [dict(C=C, beta=b, gam=g) for C in np.geomspace(0.35, 2.2, 15) for b in ([0.5, 1, 2, 4, 8] if w != "H" else [1e-6]) for g in ([0.7, 1.0, 2.0] if w != "H" else [1.0])]
        best = min(G_, key=lambda q: cost(V, {w: q}))
        for st in (1.12, 1.05):
            for _ in range(2):
                for k in (("C", "beta") if w != "H" else ("C",)):
                    for f in (1 / st, st): n_ = dict(best, **{k: best[k] * f}); best = n_ if cost(V, {w: n_}) < cost(V, {w: best}) else best
        cal[w] = {k: round(float(v), 7) for k, v in best.items()}; print("==", w, cal[w], "rms ln %.3f" % cost(V, cal) ** 0.5)
        for u in V: m = track(u, cal); y0 = u["q"]["r0"] / u["Re"]; a, b = half(u["t"], u["R"], y0), half(u["t"], m, y0); print("  %-88s half time: run %5.2f mine %5.2f ratio %.2f | end: run %.2f mine %.2f (radii)" % (u["name"][:88], a, b, b / a, u["R"][-3:].mean(), m[-3:].mean()))
    cal["E"] = dict(cal["L"]); json.dump(cal, open(os.path.join(H, "calibration2.json"), "w"), indent=1)
