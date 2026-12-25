"""Checks 1 to 3 on the real hosts and places. No real leftover meets its own companions' real speeds here."""
import sys; from b_core import *
ft = sys.argv[1]; L = leftovers(ft); T, P, o = sky(L); X = design(T, P); h = P["h"]; W = o["W"]; act = np.unique(h); s0 = width(T["mb"][h], P["R"], ft); z = zscore(T["d"], T["s"]); rng = np.random.default_rng(11); print("LOV1 blind second program, checks,", ft, "| lone discs", len(T["d"]), "hosts", len(act), "companions", len(h))
SH, CC = [], []
for _ in range(200): q = np.arange(len(z)); q[act] = act[deal(T["mb"][act], rng)]; r = fit(P["dv"], s0, z[q][h], X, T["d"][q][h], W, full=True); SH.append((r["b"], r["eb"], r["c"])); keep = r, q
SH = np.array(SH); m, e = SH[:, 0].mean(), SH[:, 0].std(ddof=1); print("1. shuffled leftovers: mean b %+.4f +- %.4f (spread %.3f, the fit's own error %.3f) -> %s" % (m, e / 200 ** .5, e, SH[:, 1].mean(), "PASS" if abs(m) < 3 * e / 200 ** .5 else "FAIL"))
r, q = keep; _, lev = np.unique(X["lev"], return_inverse=True); print("   levels (log10 of read over law) at mass step", dict(zip((9.1 + .2 * r["levs"]).round(1), r["lev"].round(3))), "gas slope %.3f" % r["c"])
dq = T["d"]; _, cell = np.unique(cellof(X, dq[h]), return_inverse=True); _, base = np.unique(X["base"], return_inverse=True); fl = np.bincount(base, r["floor"][np.unique(cellof(X, dq[q][h]), return_inverse=True)[1]]) / np.bincount(base); print("   strangers' share by ring x mass", fl.round(2))
for b in (0., .6):
    B = []
    for _ in range(40):
        sg = s0 * 10 ** (r["lev"][lev] + r["c"] * X["x"] + b * z[h]); dv = np.full(len(h), 1e9)
        while (bad := np.abs(dv) >= W).any(): dv[bad] = np.hypot(sg[bad], EV) * rng.normal(size=bad.sum())
        st = rng.random(len(h)) < fl[base]; dv[st] = rng.uniform(-W, W, st.sum()); B.append(fit(dv, s0, z[h], X, dq[h], W))
    B = np.array(B); print("2. made-up speeds, b %.1f put in: read %+.3f +- %.3f (spread of one sky %.3f) -> %s" % (b, B.mean(), B.std(ddof=1) / 40 ** .5, B.std(ddof=1), "PASS" if abs(B.mean() - b) < .06 else "FAIL"))
Y = dict(lev=np.zeros(len(h), int), base=X["base"], third=.02, gas=False, floor="same", x=np.zeros(len(h))); r = fit(P["dv"], np.full(len(h), 80.), T["mb"][h] - 10.5, Y, np.zeros(len(h)), W, full=True); print("3. companions' speed against host's ordinary mass: slope %.3f +- %.3f, %.1f errors -> %s (law alone: about 0.25)" % (r["b"], r["eb"], r["b"] / r["eb"], "PASS" if r["b"] > 5 * r["eb"] else "FAIL")); print(END)
