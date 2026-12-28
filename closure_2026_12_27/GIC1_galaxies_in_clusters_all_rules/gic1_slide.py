"""GIC1, a look beside the vote (DEPARTURES.md D5): how fast does a lone galaxy slide out of its halo on alt, and does that depend on the number of charges?   python3 -W ignore -B gic1_slide.py N SEED LIMIT | read
Start with every point mirrored through the middle: no net shift, no net motion. Growth time: straight line through log(distance of the stars' middle from the start) while it is between 0.3 and 10 kpc. No vote, no word."""
import sys, json, os; A = sys.argv[1:]; import gic1 as g, numpy as np
P = g.BIG + "/slide"; os.makedirs(P, exist_ok=True); Ms, Re = g.GAL["1e11"]; NS = g.NS
if A[0] != "read":
    N, sd, lam = int(A[0]), int(A[1]), float(A[2]); g.C.NC = N; g.C.RR = [4 / 3 * Re, 10., 30., 100.]; x, v, m, i = g.C.build("alt", Ms, Re, seed=sd)
    for a, b in ((0, NS), (NS, NS + N)): h = (b - a) // 2; x[a + h:b] = -x[a:a + h]; v[a + h:b] = -v[a:a + h]
    o, c = g.move("alt", x, v, m, None, lam=lam, Ms=Ms, seed=sd, log="%d %d %.1f" % (N, sd, lam)); json.dump(dict(N=N, seed=sd, lam=lam, t=[q["t"] for q in o], at=[q["at"] for q in o], rest=[q["rest"] for q in o]), open("%s/%d_%d_%.1f.json" % (P, N, sd, lam), "w"))
else:
    L = []
    for p in sorted(os.listdir(P)):
        z = json.load(open(P + "/" + p)); t, a = np.array(z["t"]), np.array(z["at"]); e = np.flatnonzero(a > 10); e = e[0] if len(e) else len(a); b = np.flatnonzero(a[:e] < .3); k = np.arange(b[-1] + 1 if len(b) else 0, e); s = np.polyfit(t[k], np.log(a[k]), 1)[0] if len(k) > 5 else 0.; L.append("%6d charges, seed %d, limit %.1f: grows e-fold in %s billion years (from %d readings); off by %.1f kpc after 5; at rest at the end %.2f" % (z["N"], z["seed"], z["lam"], "%.2f" % (1 / s) if s > 0 else "no", len(k), a[-1], z["rest"][-1]))
    L.append(g.END); open(g.HERE + "/gic1_slide.out", "w").write("\n".join(L) + "\n"); print("\n".join(L))
