"""Outside check of the reading's fits (L-BFGS-B on the whole dual), and the time a dwarf out of balance would last (r/S)."""
import json, os, numpy as np, twin_common as t
from scipy.optimize import minimize
S = t.Set(t.load_clusters()[0]+t.load_dwarfs()); w = 1/S.e**2
def outside(y, w, c):
    n = len(y); off = ~np.eye(n, dtype=bool); I, J = np.nonzero(off); r = (y[:, None]-y[None, :]-c)[off]; cc = c[off]
    def f(l):
        net = np.bincount(I, l, n)-np.bincount(J, l, n); x = y-net/w; return 0.5*(net**2/w).sum()-(l*r).sum(), x[J]-x[I]+cc
    o = minimize(f, np.zeros(len(r)), jac=True, method="L-BFGS-B", bounds=[(0, None)]*len(r), options=dict(maxiter=20000, maxfun=30000, ftol=1e-15, gtol=1e-8, maxcor=30))
    return -2*o.fun
for cls in (1, 2):
    for nm, dex in (("full", t.FULL), ("half", t.HALF)):
        c = t.cost(S.lM, S.lr, S.lR, cls, t.room(dex)); T, A, C, D = t.three(S.y, w, c, S.d); d = S.d
        a, b, g = outside(S.y, w, c), outside(S.y[~d], w[~d], c[np.ix_(~d, ~d)]), outside(S.y[d], w[d], c[np.ix_(d, d)])
        print(f"class {cls} {nm}: mine T {T:.5f} (broken rule {max(A['viol'], C['viol'], D['viol']):.0e}, gap {max(abs(A['gap']), abs(C['gap']), abs(D['gap'])):.0e}) outside code T {a-b-g:.5f}", flush=True)
B = {b["name"]: b for b in S.b}
for l in open(os.path.join(t.HERE, "twin_step4_c1_full.jsonl")):
    r = json.loads(l)
    if r["row"] == "dwarfs taken out one after another: 21":
        ts = [B[x]["r"]/B[x]["S"]*0.978 for x in r["who"]]; print("time r/S in million years:", ", ".join(f"{x} {q:.0f}" for x, q in zip(r["who"], ts)), "; median", round(float(np.median(ts))))
