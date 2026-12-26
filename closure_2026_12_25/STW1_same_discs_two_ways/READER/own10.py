"""STW1, the reader's own check: the gap in the climb on the mended list on one scale of distance, three sortings, with the discs drawn again for both sides; own and new discs near the discs with curves. Writes nothing."""
import os, sys, math; sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/")
import numpy as np, own1 as W, one_scale as O, own4 as X, stw1_a1 as A
e = lambda a: 10 ** (a + 10); g = np.random.default_rng(8)
own, new = A.radio(new=False), A.radio(new=True); c0 = lambda V: V["gr"] - np.mean([A.kc(a, V["z"], np.clip(V["gr"], 0, 1.1)) - A.kc(b, V["z"], np.clip(V["gr"], 0, 1.1)) for a, b in (("g_tab4", "r_tab5"), ("g_tab13", "r_tab14"))], 0)
P = {n: (V, A.in_range(V) & A.safe(V)) for n, V in (("own", own), ("new", new))}
rows = []
for D in O.SP + O.OT:
    f = 1. if D["H"] is None else O.H_OLD[D["H"]] / 67.4; rows.append((D["x"] + 2 * math.log10(f), D["hi"] + 2 * math.log10(f)))
T = np.array(rows)
def near(V, k, n=60, far=.4):
    J = np.flatnonzero(k); N = []; ok = []
    for i, t in enumerate(T):
        d = np.hypot(V["ms"][J] - t[0], V["hi"][J] - t[1]); j = np.argsort(d)[:n]
        if d[j].max() <= far: N.append(J[j]); ok.append(i)
    return dict(zip(ok, N))
R = {n: near(*P[n]) for n in P}; both = sorted(set(R["own"]) & set(R["new"])); print(f"discs with curves that have 60 look-alikes in both lists: {len(both)}")
def a0(V, N): y, gn = A.pulls(V); j = np.concatenate(N); return X.solve(y[j], gn[j], V["wt"][j])
u, v = a0(own, [R["own"][i] for i in both]), a0(new, [R["new"][i] for i in both]); s = [a0(own, [R["own"][both[i]] for i in b]) - a0(new, [R["new"][both[i]] for i in b]) for b in (g.integers(0, len(both), len(both)) for _ in range(60))]
print(f"their look-alikes, mended: PLG1's own {e(u):.3f}, new {e(v):.3f}: {u - v:+.3f} +- {np.std(s, ddof=1):.3f} dex; colour own {np.median(np.concatenate([c0(own)[R['own'][i]] for i in both])):.2f}, new {np.median(np.concatenate([c0(new)[R['new'][i]] for i in both])):.2f}; distance own {np.median(np.concatenate([own['D'][R['own'][i]] for i in both])):.0f}, new {np.median(np.concatenate([new['D'][R['new'][i]] for i in both])):.0f}; share of DESI-like star-forming only in the own list by its making")
# error with the look-alikes themselves drawn again (each disc of either list gets a random number of copies)
s = []
for _ in range(60):
    z = []
    for V, n in ((own, "own"), (new, "new")):
        c = np.bincount(g.integers(0, len(V["ms"]), len(V["ms"])), minlength=len(V["ms"])); y, gn = A.pulls(V); j = np.concatenate([R[n][i] for i in both]); w = V["wt"][j] * c[j]; k = w > 0; z.append(X.solve(y[j][k], gn[j][k], w[k]))
    s.append(z[0] - z[1])
print(f"error with the look-alikes drawn again: {np.std(s, ddof=1):.3f}")
