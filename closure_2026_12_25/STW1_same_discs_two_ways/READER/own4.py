"""STW1, the reader's own check: like for like. Each disc with a curve read at ONE ring and set against its 60 nearest discs of PLG1's own wide samples (each disc once, with its weight), all on 67.4. Writes nothing."""
import os; import numpy as np, math, own1 as W, one_scale as O
OLD, NEW = W.halos("same"), W.halos("all"); e = lambda a: 10 ** (a + 10)
def solve(y, gn, w):
    lo, hi = -12.5, -8.5
    for _ in range(26):
        m = (lo + hi) / 2; lo, hi = (m, hi) if W.wmed(y - O.law(gn, m), w) > 0 else (lo, m)
    return (lo + hi) / 2
def alike(D, l, half, near=60, far=.4, draws=100, seed=3):
    J = np.flatnonzero(l.rad if half == "radio" else ~l.rad); P = np.stack([l.ms[J], l.hi[J] if half == "radio" else l.lh[J]], 1); E, N = [], []
    for q in D:
        f = 1. if q["H"] is None else O.H_OLD[q["H"]] / 67.4; ring = (.55 * 10 ** (.506 * q["hi"] - 3.293) if half == "radio" else 1.94 * q["h"]) * f; o = np.argsort(q["r"]); r = q["r"][o] * f
        if not r[0] * .8 <= ring <= r[-1] * 1.25: continue
        t = np.array([q["x"] + 2 * math.log10(f), q["hi"] + 2 * math.log10(f) if half == "radio" else math.log10(q["h"] * f)]); d = np.hypot(*(P - t).T); j = np.argsort(d)[:near]
        if d[j].max() > far: continue
        ring = min(max(ring, r[0]), r[-1]); E.append((np.interp(ring, r, q["own"][o] * f) / ring, 2 * math.log10(np.interp(ring, r, q["V"][o])) - math.log10(ring))); N.append(J[j])
    gn, y = np.array(E).T; N = np.array(N); f = lambda i: solve(y[i], gn[i], np.ones(len(i))) - solve(l.y["measured"][N[i].ravel()], l.gn[N[i].ravel()], l.w[N[i].ravel()]); a = np.arange(len(y)); g = np.random.default_rng(seed)
    return len(y), f(a), np.std([f(g.integers(0, len(y), len(y))) for _ in range(draws)], ddof=1), e(solve(l.y["measured"][N.ravel()], l.gn[N.ravel()], l.w[N.ravel()]))
if __name__ == "__main__":
    T = (("old list, FASHI taken on 70 (as on PLG1's page)", "same", 70.), ("old list, FASHI on 74", "same", 74.), ("mended, FASHI on 74", "all", 74.), ("mended, cut at 12, FASHI on 74", "cut12", 74.), ("star masses alone", "light", 74.), ("survey alone", "survey", 74.))
    for half in ("radio", "DESI"):
        for t, n, Hf in T:
            if half == "DESI" and n in ("cut12", "survey"): continue
            l = W.L(n, NEW, 67.4, Hf); o = [alike(D, l, half) for D in (O.SP, O.OT, O.SP + O.OT)]
            print(f"{half:5s} {t:48s} " + "; ".join(f"{k} {m} discs {d:+.3f} +- {s:.3f} (look-alikes {v:.3f})" for k, (m, d, s, v) in zip(("SPARC", "the 63", "both"), o)))
