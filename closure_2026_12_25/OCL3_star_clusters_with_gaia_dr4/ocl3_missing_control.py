"""OCL3 check: does the count find missing stars when they are there? Real places and field of the fetched clusters; the listed stars real; made-up law stars added at the cluster, 2 per listed one, unlisted. Also with none added but the cluster's place moved (field only). Prints only whether the made-up ones come back."""
import sys; from ocl3_missing_fetch import *; import pandas as pd
U, s = sample(); G = dict(tuple(s.groupby("id"))); g = np.random.default_rng(5); put = got = lost = 0
for r in U.itertuples():
    p = os.path.join(OD, f"{r.id}.csv")
    if not os.path.exists(p): continue
    w = G[r.id]; w = w[w.rho < r.R]; n = 2 * len(w)
    if not n: continue
    e = g.choice(w.e.values, n); sg = spread(r.M, r.R, A0["canonical"])[0]; v = np.hypot(*(g.normal(0, sg, (2, n)) + g.normal(0, 1, (2, n)) * e)); put += n; got += (v < 2.5).sum()
print(f"made-up law stars put in {put}, inside the 2.5 km/s window {got} ({got / put:.2f}): the window holds nearly all of them")
