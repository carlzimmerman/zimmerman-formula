#!/usr/bin/env python3
"""GSP2, AFTER THE FACT: the first program's false trends miss a part, found by the blind program. Checked here with the first program's own fit.
Wrong way (gsp2.py, and GSP1 before it): the truth is drawn behind each listed star mass without looking at age or colour. But of two discs with one listed mass the older one is more often the truly heavier one.
Right way: a truth is made first, with its ages and colours; then star and gas masses are blurred, and everything is worked out again from the blurred ones.
  python3 -B gsp2_false_trend.py      also for GSP1's colour fit, on all its discs
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import gsp2 as Q, numpy as np
S, L10 = Q.S, np.log10
def right(t, q, a0, cols, rng, e=0.12, M=30):
    """false trends of gas share and of the last column; the truth is first drawn in so that the blurred sample is as wide as the listed one"""
    P = np.column_stack([np.ones(len(t["ms"])), t["mg"], t["mg"] ** 2] + [q[c] for c in cols] + [q[c] ** 2 for c in cols]); m = P @ np.linalg.lstsq(P, t["ms"], rcond=None)[0]; r = t["ms"] - m; true = m + r * np.sqrt(max(1 - e * e / r.var(), 0)); o = []; Z = (np.zeros(len(r)),) * 2; ft = S.fore(dict(t, ms=true, sl=Z), "law", a0, e=1e-6)
    for _ in range(M):
        n = dict(t, ms=true + e * rng.normal(size=len(r)), mg=t["mg"] + t["eg"] * rng.normal(size=len(r))); n["mb"] = L10(10 ** n["ms"] + 10 ** n["mg"]); n["x"] = n["mg"] - n["ms"] - S.mid(np.clip(n["mb"], 8.5, 11.5)); n["sl"] = S.slopes(n["ms"], n["mg"]); y = ft - S.fore(n, "law", a0) + 0.08 * rng.normal(size=len(r)); k = (n["mb"] >= 9) & (n["mb"] < 11.5); f = Q.fit(y[k], [n["x"][k]] + [q[c][k] for c in cols], n["mb"][k])[0]; o.append((f[0], f[-1]))
    return np.mean(o, 0), np.std(o, 0) / M ** .5
for w in Q.SEED:
    t, q, _ = Q.load(w); a0 = Q.A0["canonical"]; y = t["v"] - S.fore(t, "law", a0); rng = np.random.default_rng(8)
    for lab, cols in (("size", ("s",)), ("size, age", ("s", "d")), ("size, colour", ("s", "c")), ("size, colour, age", ("s", "c", "d"))):
        raw = Q.fit(y, [t["x"]] + [q[c] for c in cols], t["mb"])[0]; (g, l), (eg, el) = right(t, q, a0, cols, rng)
        print(f"[{w} canonical, discs with a spectrum] beside {lab:18s}: gas share measured {raw[0]:+.3f}, false {g:+.3f}, left {raw[0] - g:+.3f} | {cols[-1]}'s own slope measured {raw[-1]:+.3f}, false {l:+.3f} +- {el:.3f}, left {raw[-1] - l:+.3f}", flush=True)
