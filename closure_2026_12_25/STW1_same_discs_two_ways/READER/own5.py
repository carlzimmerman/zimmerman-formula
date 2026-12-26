"""STW1, the reader's own check: does the measured a0 climb with mass on the mended list, sorted by DESI's star mass, by own star mass, by ordinary mass; and by bins of own star mass in each half. Catalogue distances for the climbs (as PLG1), 67.4 for the bins (as the reader's table 10). Writes nothing."""
import os; import numpy as np, own1 as W
e = lambda a: 10 ** (a + 10); EF = W.EF; g = np.random.default_rng(5)
for name in ("same", "all", "cut12"):
    H = W.halos("same" if name == "same" else "all"); l = W.L(name, H, None); md = l.S.lmd.values.astype(float); cl = (md >= EF[0]) & (md < EF[-1]); print(f"\n{name}")
    for t, x in (("DESI's star mass", md), ("own star mass", l.ms), ("ordinary mass", l.mb)):
        if t == "DESI's star mass": E = EF
        else:
            # six classes that hold the same shares of discs (by weight, halves alike) as DESI's six classes do
            p = np.array([np.mean([l.w[k & (md < v)].sum() / l.w[k].sum() for k in (l.rad, ~l.rad)]) for v in EF]); q = [np.array([(lambda o, c: x[o][min(np.searchsorted(c, v * c[-1]), len(o) - 1)])(np.flatnonzero(k)[np.argsort(x[k])], np.cumsum(l.w[np.flatnonzero(k)[np.argsort(x[k])]])) for v in p]) for k in (l.rad, ~l.rad)]; E = np.mean(q, 0)
        C = W.classes(l, x, E); r = {k: W.climb(l, C, k) for k in ("measured", "three", "frozen")}; b = [W.climb(l, C, "measured", g)[0] for _ in range(40)]
        h = [W.climb(l, [[q[j]] for q in C], "measured")[0] for j in (0, 1)]; h3 = [W.climb(l, [[q[j]] for q in C], "three")[0] for j in (0, 1)]
        print(f"   sorted by {t:18s} edges " + " ".join(f"{v:.2f}" for v in E) + f" | measured {r['measured'][0]:+.3f} +- {np.std(b, ddof=1):.3f} (radio {h[0]:+.2f}, DESI {h[1]:+.2f}); halos three {r['three'][0]:+.3f} (radio {h3[0]:+.2f}, DESI {h3[1]:+.2f}), frozen {r['frozen'][0]:+.3f}; gap {r['three'][0] - r['measured'][0]:+.3f} | by class " + " ".join(f"{e(v):.2f}" for v in r["measured"][1]))
print("\nbins of own star mass, 67.4")
for name in ("same", "all"):
    l = W.L(name, W.halos(name), 67.4, 70. if name == "same" else 74.); ms = l.S.lms.values.astype(float)
    for h, k in (("radio", l.rad), ("DESI", ~l.rad)):
        o = []
        for a, b in ((8.5, 9.3), (9.3, 9.7), (9.7, 10.1), (10.1, 10.5), (10.5, 11.3)):
            j = np.flatnonzero(k & (ms >= a) & (ms < b)); o.append((len(j), e(l.a0("measured", [j])), np.std([l.a0("measured", [g.choice(j, len(j))]) for _ in range(40)], ddof=1), e(l.a0("three", [j]))))
        print(f"   {name:5s} {h:5s} measured " + ", ".join(f"{v[1]:.2f} ({v[2]:.2f})" for v in o) + "; halos three " + ", ".join(f"{v[3]:.2f}" for v in o) + f"; discs {[v[0] for v in o]}")
