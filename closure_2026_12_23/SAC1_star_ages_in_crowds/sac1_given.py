"""SAC1: writes the second writer's table (no misses, no star ages in it)."""
from sac1_lib import *; o = []; Q, R = discs("canonical"); Q2, _ = discs("alt")
for i, (q, p) in enumerate(zip(Q, Q2)): d = q.d; o.append(pd.DataFrame({**{c: d[c].values for c in ("ra", "dec", "cz", "D", "inc", "k", "gr", "r0", "ebv", "w1", "lms", "lmhi")}, "S_can": q.S, "S_alt": p.S, "err": q.sp, "set": q.tag, "like": i * 100000 + q.g, "y": q.y, "lone": q.lone}))
t = pd.concat(o, ignore_index=True); t.to_csv(os.path.join(PUB, "given.csv"), index=False); print(len(t))
