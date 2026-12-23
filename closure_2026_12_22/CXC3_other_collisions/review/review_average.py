"""Review of CXC3, claim 2: the clock's average lens lag over gas lag, own code, from the stored looks. No vote.
nice -n 10 python3 -B review_average.py > review_average.out"""
import json, glob, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(H + "/../../.."); RUNS = ROOT + "/_external_data/cxc3/runs/"
RING = {0: .02, 150: .16, 300: .33, 450: .49}
def read(kind):
    out = []
    for p in sorted(glob.glob(RUNS + kind + "_n1_*.json")):
        o = json.load(open(p))
        if o["tag"]: continue
        f = np.array([q for q in o["frames"] if q[3] == 1 and q[21] > .99])
        if len(f) < 3: continue
        t = f[:, 0]; edge = np.r_[t[0], (t[1:] + t[:-1]) / 2, t[-1]]; w = np.diff(edge); w = w / w.sum()   # share of the run's time that a look stands for
        out.append(dict(R=o["R"], b=round(1000 * o["b"]), v=o["vf"], m=o["set"], f=f, w=w, bad=o["mom"] > .01 and o["frames"][-1][21] > .99))
    return out
def pieces(runs, sm=1, ring=True, cut=lambda f, g, x, h: np.ones(len(f), bool), light=False):
    G, X, W, K = [], [], [], []
    for k, o in enumerate(runs):
        for h in (0, 1):
            if light and not (h == 1 and o["m"] == "5to1"): continue
            g, x = o["f"][:, 5 + 8 * h], o["f"][:, 6 + 8 * h + sm]; q = cut(o["f"], g, x, h); G.append(g[q]); X.append(x[q]); W.append(o["w"][q] * (RING[o["b"]] if ring else 1)); K.append(np.full(q.sum(), k))
    return [np.concatenate(z) if z else np.zeros(0) for z in (G, X, W, K)]
def sl(p): g, x, w, _ = p; return (w * g * x).sum() / (w * g * g).sum() if len(g) else np.nan
def mock(p, rng, n=2000, N=72, e=.06, systems=30):
    """made-up surveys: 30 runs drawn, 72 pieces from them, 60 kpc of error on both offsets; slope as measured"""
    g, x, w, k = p; ks = np.unique(k); wk = np.array([w[k == i].sum() for i in ks]); idx = {i: np.flatnonzero(k == i) for i in ks}; r = []
    for _ in range(n):
        s = rng.choice(ks, systems, p=wk / wk.sum()); j = np.array([rng.choice(idx[i], p=w[idx[i]] / w[idx[i]].sum()) for i in np.r_[s, s, s[:N - 2 * systems]]]); a = g[j] + e * rng.normal(size=N); b = x[j] + e * rng.normal(size=N); r.append((a * b).sum() / (a * a).sum())
    return np.array(r)
if __name__ == "__main__":
    C, B = read("clock"), read("bodies"); RR = (.3, .4, .5, .7, 1.); rng = np.random.default_rng(5)
    print("clock runs %d, bodies %d" % (len(C), len(B))); ordn = lambda S, R, v=(1, 1.5): [o for o in S if o["R"] == R and o["v"] in v]
    def line(lab, S=C, Rs=RR, v=(1, 1.5), **k): print("%-66s" % lab + "  ".join("%5.2f" % sl(pieces(ordn(S, R, v), **k)) for R in Rs), flush=True)
    print("%-66s" % "slope, by R:" + "  ".join("%5.1f" % r for r in RR))
    line("the lane's rule, starts x1 and x1.5"); line("  the same, start x1 only", v=(1,)); line("  the same, start x1.5 only", v=(1.5,)); line("  the same, start x2.2 only", v=(2.2,)); line("  starts x1, x1.5 and x2.2", v=(1, 1.5, 2.2))
    for i, s in ((0, 50), (2, 150)): line("  maps of %d kpc" % s, sm=i); line("  maps of %d kpc, start x1.5 only" % s, sm=i, v=(1.5,))
    line("  offsets 0 to 450 alike", ring=False)
    line("  way out only", cut=lambda f, g, x, h: f[:, 4] > 0); line("  way back only", cut=lambda f, g, x, h: f[:, 4] < 0); line("  way out only, maps of 50 kpc", sm=0, cut=lambda f, g, x, h: f[:, 4] > 0)
    line("  galaxies at least 300 kpc apart", cut=lambda f, g, x, h: f[:, 1] > .3); line("  gas lag at most 300 kpc", cut=lambda f, g, x, h: g < .3); line("  gas lag at most 200 kpc", cut=lambda f, g, x, h: g < .2); line("  gas lag at most 200 kpc, maps of 50 kpc", sm=0, cut=lambda f, g, x, h: g < .2)
    line("  galaxies over 300 apart, gas lag 30 to 300, maps of 50", sm=0, cut=lambda f, g, x, h: (f[:, 1] > .3) & (g < .3) & (g > .03))
    one = lambda f, g, x, h: ~(np.abs(f[:, 7] + f[:, 15] - f[:, 1]) < .1 * f[:, 1]); line("  looks with one shared lens peak between the halves left out", cut=one)
    line("  the light half of 5.7 and 1.2 only", light=True); line("  the light half only, maps of 50 kpc", light=True, sm=0)
    line("  the light half only, maps of 50 kpc, gas lag at most 300 kpc", light=True, sm=0, cut=lambda f, g, x, h: g < .3); line("  the light half only, gas lag at most 300 kpc", light=True, cut=lambda f, g, x, h: g < .3); line("  the light half only, maps of 50 kpc, start x1 only", light=True, sm=0, v=(1,))
    print("%-66s" % "median gas lag (kpc), by time" + "  ".join("%5.0f" % (1000 * np.median(np.random.default_rng(1).choice(q[0], 20000, p=q[2] / q[2].sum()))) for q in (pieces(ordn(C, R)) for R in RR)))
    print("%-66s" % "share of the slope's weight (gas lag squared) from gas lags over 300 kpc" + "  ".join("%5.2f" % ((q[2] * q[0] ** 2)[q[0] > .3].sum() / (q[2] * q[0] ** 2).sum()) for q in (pieces(ordn(C, R)) for R in RR)))
    print("bodies, R 0.3 0.5 0.7"); [line("  " + l, B, (.3, .5, .7), **k) for l, k in (("the lane's rule", {}), ("start x1 only", dict(v=(1,))), ("maps of 50 kpc", dict(sm=0)), ("gas lag at most 300 kpc", dict(cut=lambda f, g, x, h: g < .3)))]
    print("\nmade-up surveys of 30 systems, 72 pieces, 60 kpc of error on each offset: median (16 to 84 per cent), share at or below 0.10 / 0.29")
    for lab, S, Rs, v, sm, cut in (("clock, maps of 100", C, RR, (1, 1.5), 1, 9), ("clock, maps of 50", C, RR, (1, 1.5), 0, 9), ("clock, maps of 50, start x1.5", C, RR, (1.5,), 0, 9), ("clock, maps of 50, gas lag up to 300", C, RR, (1, 1.5), 0, .3), ("bodies, maps of 100", B, (.3, .5, .7), (1, 1.5), 1, 9)):
        for R in Rs: r = mock(pieces(ordn(S, R, v), sm=sm, cut=lambda f, g, x, h: g < cut), rng); print("  %-38s R %.1f: %.2f (%.2f to %.2f), %.3f / %.3f; scatter %.2f" % (lab, R, np.median(r), *np.quantile(r, (.16, .84)), (r <= .1).mean(), (r <= .29).mean(), r.std()), flush=True)
    # blind program's own looks, 3 offsets, 2 mass ratios
    z = np.load(ROOT + "/closure_2026_12_22/CXC3B_blind_other_collisions/cxc3b_lags.npz"); print("\nthe blind program's looks (particles), same rule, rings 0.04, 0.32, 0.64 around 0, 150, 300 kpc; maps of 50 / 100 / 150")
    for kind, v in (("clock", ("v1", "v1.5")), ("clock", ("v1",)), ("clock", ("v1.5",)), ("bodies", ("v1", "v1.5"))):
        for R in (300, 500, 1000):
            r = []; nr = 0
            for s in (0, 1, 2):
                a = b = 0.; nr = 0
                for n in z.files:
                    q = n.split("_")
                    if len(q) != 5 or q[0] != kind or q[1] != "R%d" % R or q[3] not in v: continue
                    f = z[n]; f = f[np.isin(f[:, 0], (1, 2))]
                    if len(f) < 3: continue
                    nr += 1; w = np.gradient(f[:, 1].astype(float)); w = w / w.sum() * {"o0": .04, "o150": .32, "o300": .64}[q[2]]
                    for h in (0, 1): g, x = f[:, 3 + 4 * s + 2 * h], f[:, 4 + 4 * s + 2 * h]; a += (w * g * x).sum(); b += (w * g * g).sum()
                r.append(a / b if b else np.nan)
            print("  %-6s %-9s R %4d (%2d runs): %.2f / %.2f / %.2f" % (kind, "+".join(v), R, nr, *r))
    for R in (300, 500, 1000):
        a = b = 0.
        for n in z.files:
            q = n.split("_")
            if len(q) == 5 and q[0] == "clock" and q[1] == "R%d" % R and q[3] == "v1":
                f = z[n]; f = f[np.isin(f[:, 0], (1, 2))]; w = np.gradient(f[:, 1].astype(float)); w = w / w.sum() * {"o0": .04, "o150": .32, "o300": .64}[q[2]]
                for h in (0, 1): g, x = f[:, 27 + 2 * h], f[:, 28 + 2 * h]; a += (w * g * x).sum(); b += (w * g * g).sum()
        print("  clock v1, R %d, maps of 50 kpc, a peak made by the galaxies' own mass is no lens peak: %.2f" % (R, a / b))
    print("CXC3 review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
