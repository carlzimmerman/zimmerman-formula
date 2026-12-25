"""WBM17: how well can the pairs tell Newton from the law? Made-up skies only. python3 -B wbm17_power.py SMIN ERRMAX PMAX NSKY [near|far]"""
import sys, time
from wbm17_lib import *
smin, em, pm, n = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); w = sys.argv[5] if len(sys.argv) > 5 else "all"
D = pairs(smin, em, pm, None if w == "all" else (lambda D: D["far"] == (w == "far"))); c = corners(n); t = time.time(); r = {k: [] for k in ("N", "Bcan", "Balt")}
for i in range(n):
    al = W.alpha_of(D["s"], c[i]); r["N"].append(readings(D, made(D, al, 1000 + i)))
    for ft in ("can", "alt"): r["B" + ft].append(readings(D, made(D, al, (2000 if ft == "can" else 3000) + i, (W.TARGET[ft], W.A0[ft]))))
y = D["gN"] / W.A0["can"]; o = "s>%.1f err<%.2f P<%d %s: pairs %d, below a0 %d, above 4 a0 %d |" % (smin, em, pm, w, len(y), (y < 1).sum(), (y > 4).sum())
for ft in ("can", "alt"):
    for k in (ft, "q" + ft): N, Bo = np.array([q[k] for q in r["N"]]), np.array([q[k] for q in r["B" + ft]]); sd = np.sqrt(.5 * (N.var(ddof=1) + Bo.var(ddof=1))); o += " %s N %.3f B %.3f sd %.3f -> %.1f errors |" % (k, N.mean(), Bo.mean(), sd, (Bo.mean() - N.mean()) / sd)
print(o, "%.0f s" % (time.time() - t))
