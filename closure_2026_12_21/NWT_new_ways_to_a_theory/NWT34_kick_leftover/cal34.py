"""NWT34 calibration on the NO-KICK lump only: q(z) so that M200(z) follows the standard history, and (k0, p) of the tangential
speeds so that the profile is NFW.  Writes cal34.json.  usage: cal34.py M0 (scan one mass) | cal34.py merge"""
import sys, json, os, time
from lib34 import *
XS = np.array([.02, .03, .05, .1, .2, .4, .7, 1.])
def growth(M0, k0, p, q=None, it=6, N=3000, epsc=0.):
    q = np.full(8, 1.6) if q is None else np.array(q)
    for _ in range(it):
        rat = np.ones(8); fac = 0
        for sd in (1, 2):
            L = Lump(M0, seed=sd, N=N, k0=k0, p=p, q=q, epsc=epsc); r = L.run(table=True); R, M = L.track(r["tab"], 1 + QB)
            fac = fac + 0.5 * np.array([np.interp(-z, -L.z, M) for z in ZQ]) / Mz(M0, ZQ)
        rat = np.clip(1 / np.maximum(fac, 1e-3), 0.6, 1.6); q = np.clip(q * rat ** 0.8, 0.5, 6.)
    return q, fac
def prof(M0, k0, p, q, N=6000, seeds=(1, 2)):
    out = []
    for sd in seeds:
        L = Lump(M0, seed=sd, N=N, k0=k0, p=p, q=q); r = L.run(); row = []
        for o, z in enumerate(ZOUT):
            tot = r["M"][o] * (1 + QB); r2, m2 = L.so(tot, z, 200.); c = ctarget(m2, z); row.append([L.cum(tot, x * r2) / (m2 * mnfw(c * x) / mnfw(c)) for x in XS] + [m2 / float(Mz(M0, z))])
        out.append(row)
    return np.mean(out, 0)
if __name__ == "__main__":
    if sys.argv[1] == "merge":
        d = {f"{m:.0e}": json.load(open(os.path.join(CACHE, f"cal_{m:.0e}.json"))) for m in MGRID}; json.dump(d, open(os.path.join(HERE, "cal34.json"), "w"), indent=0)
        for k, v in d.items(): print(k, "k0 %.2f p %.2f worst %.2f" % (v["k0"], v["p"], v["score"]), "M200/M(z)", np.round([r[-1] for r in v["prof"]], 2), "z0 profile/NFW", np.round(v["prof"][0][:-1], 2))
        sys.exit()
    for M0 in map(float, sys.argv[1:]):
        t = time.time(); best = None; q = None; tab = []; G0 = XS >= 0.02
        def ev(k0, p, q, it, N=4000, seeds=(1, 2)):
            q, f = growth(M0, k0, p, q, it=it, N=N); a = prof(M0, k0, p, q, N=N, seeds=seeds); l = np.log(np.maximum(a[0][:-1], 1e-3)); return q, a, float(np.max(np.abs(l))), float(l[1:5].mean())
        for p in (0.0, -0.05, -0.1, -0.15, -0.2):
            lo, hi = 0.15, 0.7
            for i in range(6):                                       # bisect k0 on the mean inner log ratio, keep the smallest worst ratio
                k0 = 0.5 * (lo + hi); q, a, sc, mn = ev(k0, p, q, 6 if q is None else 3); tab.append([p, k0, sc, mn])
                if best is None or sc < best[0]: best = (sc, k0, p, q.copy())
                if mn > 0: lo = k0
                else: hi = k0
        sc, k0, p, q = best; q, a, sc, mn = ev(k0, p, q, 3, N=6000, seeds=(1, 2, 3))
        json.dump(dict(M0=M0, k0=k0, p=p, q=q.tolist(), score=sc, prof=a.tolist(), scan=tab), open(os.path.join(CACHE, f"cal_{M0:.0e}.json"), "w"))
        print(f"{M0:.0e}", round(k0, 3), p, "best in scan %.2f, final %.2f" % (best[0], sc), np.round(q, 2), "prof", np.round(a, 2).tolist(), [[x[0], round(x[1], 2), round(x[2], 2)] for x in tab], f"{time.time()-t:.0f}s", flush=True)
