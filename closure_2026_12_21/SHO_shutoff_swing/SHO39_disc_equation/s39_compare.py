"""SHO39 check, set A: why do the rough versions (s39_phys: flaring layer .15 + .08 R; random motion over the OBSERVED speed) and the computed ones (s39_ord) disagree?"""
import numpy as np, s39_fit as F, s39_phys as Q, s39_ord as O, s39_vars as W
C = F.C; T = W.T; N = F.names("A")
tabs = dict(flare=Q.gas("flare"), thick_new=O.ord_("10", 1., 0.), press_obs=Q.press(10.), press_new=O.ord_("10", 0., 1.))
L = list(tabs); S = F.build(N, tabs=[T] + [tabs[k] for k in L], cut=F.OUT)
base = F.fit(S, A=[0.] * 5); print("plain round, beyond", round(base["f"], 1)); nm = base["names"]
for i, k in enumerate(L):
    A = [0.] * 5; A[i + 1] = 1.; r = F.fit(S, A=A); e = np.array(base["each"]) - np.array(r["each"])
    B = [0.] * 5; B[i + 1] = None; q = F.fit(S, A=B); j = np.argsort(e)
    print(f"{k:10s} at 1: {base['f'] - r['f']:+.1f}; free {q['val'][1]:+.2f} +- {q['err'][1]:.2f}, gain {base['f'] - q['f']:.1f}")
    print("     worst", [(nm[m], round(float(e[m]), 1)) for m in j[:6]], "best", [(nm[m], round(float(e[m]), 1)) for m in j[-6:]])
for n in ("UGC00731", "DDO170"):
    x = F.NM[n]; k = C.used(x) & F.OUT(x); print(n, "R", np.round(x["R"][k], 1))
    for t in L: print("   ", t.ljust(10), np.round(50 * tabs[t](x)[2, 2][k], 1), "(per cent in V)")
    z = np.load(f"cache/gas_{n}.npz"); o = np.load(f"cache/ord_{n}.npz")
    print("    SPARC gas pull", np.round((x["g"] / x["R"])[k], 0)); print("    my thin rings ", np.round(z["thin"][k], 0), np.round(o["thin"][k], 0))
    print("    flare", np.round(z["flare"][k], 0), "new", np.round((o["thin"] + o["d10"])[k], 0), "h", np.round(o["h10"][k], 2))
r = []
for x in C.RAW:
    if x["n"] in N:
        z = np.load(f"cache/ord_{x['n']}.npz"); g = x["g"] / x["R"]; k = C.used(x) & (g > .1 * g.max())
        if k.any(): r.append(np.median(z["thin"][k] / g[k]))
print("my thin-ring pull over SPARC's, median per galaxy, 5/25/50/75/95 per cent:", np.round(np.percentile(r, [5, 25, 50, 75, 95]), 2))
