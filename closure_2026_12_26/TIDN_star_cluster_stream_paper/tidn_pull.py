"""TIDN: which multiple of Newton's pull fits the stream best? A pull k times Newton's is the same as a cluster k times as heavy as listed; its doors stand k^(1/3) times farther out. For k = 1, 1.45, 2, 4, 8, 16 TID1's first program worked out what is asked of every cluster (AFTER/after_pull_ask.py); here the misfit of each is set beside that of k = 1, with errors from clusters drawn again, for the real clusters and for its made-up skies. Worked out after the reading; first program only; no word rests on it. python3 -B -W ignore tidn_pull.py -> tidn_pull.out, tidn_pull.json
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(H, "..", "TID1_does_the_tide_move_small_star_clusters")]
from tid1_flow import *
OUT, J = [], {}
def say(s): print(s, flush=True); OUT.append(s)
c, m = flowload(); C = c.set_index("id"); T = {"1": "fore", "1.45": "E145", "2": "L2", "4": "L4", "8": "L8", "16": "L16"}; A = {k: flowasked(t) for k, t in T.items()}; A05 = flowasked("sizeup"); g = np.random.default_rng(5); DRAW = 400
def look(lab, ids, G, E, level=.92, wrong=0.):
    """squares of (read - asked - one growth) in errors, none above 9, asked taken at the strength that made-up Newton skies read (0.92); the errors hold the scatter from cluster to cluster found for k = 1, the same for every k. wrong: the listed sizes are taken to be wrong by so many dex, by lot, cluster by cluster: a cluster 10^s times larger than listed is asked what a pull 10^(-3 s) times as strong asks (between the stored pulls by straight lines in log k; half Newton's pull = the size 0.1 dex larger)"""
    U = C.loc[ids]; k = ((U.age > 8) & (U.distance_50 < 2000)).values; ids, G, E, U = ids[k], G[k], E[k], U[k]; r = np.nan_to_num(U.radial_velocity_error.values, nan=5.) / U.distance_50.values; v0 = None; Y, Q, n = {}, {}, len(ids)
    if wrong: s = g.normal(0, wrong, n); lk = np.log10([.5] + [float(t) for t in A]); st = np.stack([A05.loc[ids].values] + [A[t].loc[ids].values for t in A])
    for t in A:
        a = A[t].loc[ids]
        if wrong: x = np.clip(np.log10(float(t)) - 3 * s, lk[0], lk[-1]); i = np.clip(np.searchsorted(lk, x) - 1, 0, len(lk) - 2); f = ((x - lk[i]) / (lk[i + 1] - lk[i]))[:, None]; a = a.copy(); a.iloc[:, :] = st[i, np.arange(n)] * (1 - f) + st[i + 1, np.arange(n)] * f
        S = Stack(G, E, a, r); S.read(2)
        if v0 is None: v0 = S.v
        Y[t] = S.y - level * (S.X[:, 0] + S.X[:, 1]); z = S.X[:, 2]
    q = 1 / (v0 + .006 ** 2); own = S.c
    def mis(w):
        o = {}
        for t in A:
            gr = (w * q * z * Y[t]).sum() / (w * q * z * z).sum(); o[t] = (w * np.minimum((Y[t] - gr * z) ** 2 * q, 9)).sum()
        return np.array([o[t] for t in A])
    base = mis(np.ones(len(q))); D = np.array([mis(np.bincount(g.integers(0, n, n), minlength=n).astype(float)[own]) for _ in range(DRAW)]); D = D - D[:, :1]; d = base - base[0]; J[lab] = dict(misfit=base.tolist(), less=d.tolist(), err=D.std(0).tolist(), best=list(A)[int(np.argmin(base))])
    say(f"{lab:16s} n {n} | misfit at once Newton's pull {base[0]:.0f}; more (+) or less (-) at " + ", ".join(f"{t} times {d[i]:+.0f} +- {D[:, i].std():.0f}" for i, t in enumerate(A) if i) + f" | best {J[lab]['best']}")
z = np.load(os.path.join(BIG, "flow_read.npz")); look("the real sky", z["id"], z["G"], z["E"])
for w in (.07, .1):
    for f in sorted(glob.glob(os.path.join(BIG, "flowmock_tide_[0-9].npz"))): z = np.load(f); look(f"Newton and tide {f[-5]}, listed sizes wrong by {w} dex", z["id"], z["G"], z["E"], wrong=w)
for kind, name in (("tide", "Newton and tide"), ("law", "galaxies' law"), ("dirt", "a sixth strays"), ("lost", "fast stars lost")):
    for f in sorted(glob.glob(os.path.join(BIG, f"flowmock_{kind}_[0-9].npz"))): z = np.load(f); look(f"{name} {f[-5]}", z["id"], z["G"], z["E"])
open(os.path.join(H, "tidn_pull.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(H, "tidn_pull.json"), "w"), indent=1)
