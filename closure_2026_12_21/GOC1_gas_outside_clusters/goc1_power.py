#!/usr/bin/env python3
"""GOC1: how often the frozen rule returns each word when the truth is known (mocks on empty-sky noise; no cluster is read).   python3 goc1_power.py -> goc1_power.out (15 s)"""
import sys; A_ = sys.argv; sys.argv = ["x"]
from goc1 import *; import goc1 as G
TR = {"same share everywhere, 0.37": (.37, .37), "0.37 inside, 0.92 outside": (.37, .92), "0.37 inside, 1.2 outside": (.37, 1.2), "law's own pull: 0.37 inside, 0.3 outside": (.37, .3)}
for n, (a, b) in TR.items(): G.TRUTH[n] = (lambda a, b: lambda x: np.where(x < 1, a, b))(a, b)
def one(a):
    t, s = a; G.fit = lambda S, **k: _keep(S, k); r = G.mock(("light", t, s)); return t, _keep.o
def _keep(S, k): o = fit(S, **k); _keep.o = (summary(o), float(o["a"][2]), float((o["b"][:, 1] - o["b"][:, 0]).std())); return o
if __name__ == "__main__":
    with Pool(6) as p: R = p.map(one, [(t, s) for t in TR for s in range(120)], chunksize=5)
    O = []
    for t in TR:
        q = [r[1] for r in R if r[0] == t]; w = [word(x[0]) for x in q]; D = np.array([x[0]["D"] for x in q]); m = np.array([x[0]["s_out"] - x[1] for x in q])
        O.append(f"{t:42s} " + "  ".join(f"{k} {100 * w.count(k) / len(w):.0f}%" for k in ("FOUND OUTSIDE", "SOME FOUND", "UNDECIDED", "MISSING THERE TOO")) + f"   out - in {np.median(D):+.2f}, scatter {D.std():.2f}, quoted {np.median([x[0]['eD'] for x in q]):.2f};  out - (0.3 to 1 R500) {np.median(m):+.2f}, scatter {m.std():.2f}"); print(O[-1])
    open(os.path.join(HERE, "goc1_power.out"), "w").write("\n".join(O) + "\n")
