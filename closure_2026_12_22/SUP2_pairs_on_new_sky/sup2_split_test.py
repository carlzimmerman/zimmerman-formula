"""SUP2, before the full reading: why does the old check (b) miss by 3.1 errors on the full sky? Singles only; no shear of a pair is read.
The 100 singles of a member are random draws, so any 50 against the other 50 is as good a split as the one SUP1's code takes. 4,000 random splits give the scatter to expect.
Also (b2), the check that counts, repeated with 40 other splits by galaxy. python3 -B sup2_split_test.py <A_decade> [far] -> sup2_split_test.out (appended by the caller). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys; import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); nm = sys.argv[1]; far = "far" if "far" in sys.argv[2:] else ""; L = os.path.join(H, "..", "..", "_external_data", "sup2", nm, "tree" + far, "a", "b"); os.chdir(L); sys.path.insert(0, L)
import sup1_grade as G
s = G.Sums("2"); w = s.w(range(5)); K, n, NP = G.K, G.n, G.NP; sid = G.C["sid"]; pt = s.F["spatch"]; NR = int(s.F["sNR"]); O, R = s.d["s"], s.d["sr"]
col = np.tile(np.arange(2 * K), n); key = pt * 2 * K + col
f = lambda x: np.stack([np.bincount(key, x[:, i], NP * 2 * K).reshape(NP, 2 * K) for i in range(5)], -1)   # patch, column, ring
a0, r0, r2 = f(O[:, 0]), f(R[:, 0]), f(R[:, 2])
def half(cols):                                                              # sum over both members, all rows and without each patch
    o = 0
    for m in (0, 1):
        c = K * m + cols; t = lambda x: (lambda p: np.r_[p.sum(0)[None], p.sum(0)[None] - p])(x[:, c].sum(1)); o = o + NR * t(a0) / t(r2) - t(r0) / t(r2)
    return o @ w
def ratio(p): x = half(p[:K // 2]) / half(p[K // 2:]); return x[0], G.je(x[1:])
b = ratio(np.arange(K)); rng = np.random.default_rng(11); T = np.array([ratio(rng.permutation(K)) for _ in range(4000)]); lr = np.log(T[:, 0]); p = np.mean(np.abs(lr) >= abs(np.log(b[0])))
print(f"{nm}{far}: (b) as SUP1's code takes it {b[0]:.3f} +- {b[1]:.3f} (its own error), {abs(b[0] - 1) / b[1]:.1f} errors")
print(f"  4,000 random splits of the same picks: middle {np.median(T[:, 0]):.3f}, scatter {T[:, 0].std():.3f}; the own error of a split runs from {np.quantile(T[:, 1], .05):.3f} to {np.quantile(T[:, 1], .95):.3f}; a split as uneven as (b) or worse: {p:.3f} of them, {abs(np.log(b[0])) / lr.std():.1f} times the scatter")
print(f"  splits that fail (b)'s line of 3 own errors: {np.mean(np.abs(T[:, 0] - 1) > 3 * T[:, 1]):.3f}; so the choice of picks alone moves the whole sum of singles, and Q, by about {lr.std() / 2:.3f}")
dr = np.array([half(np.arange(i, i + 20))[0] for i in range(0, K, 20)]); print(f"  the five draws of 20, each over their mean: {np.round(dr / dr.mean(), 3)}")
row = np.arange(len(sid.ravel())); ok_ = sid.ravel()
def bysplit(seed):
    h = (np.random.default_rng(seed).random(sid.max() + 1) < .5)[ok_]; v = []
    for q in (h, ~h):
        o = 0
        for m in (0, 1): k = q & (col // K == m); t = lambda x: (lambda p: np.r_[p.sum(0)[None], p.sum(0)[None] - p])(np.array([np.bincount(pt[k], x[k, i], NP) for i in range(5)]).T); o = o + NR * t(O[:, 0]) / t(R[:, 2]) - t(R[:, 0]) / t(R[:, 2])
        v.append(o @ w)
    x = v[0] / v[1]; return x[0], G.je(x[1:])
B = np.array([bysplit(i) for i in range(5, 45)]); z = np.abs(B[:, 0] - 1) / B[:, 1]
print(f"  (b2) by galaxy, 40 splits (the first is the frozen one, {B[0, 0]:.3f} +- {B[0, 1]:.3f}): middle {np.median(B[:, 0]):.3f}, scatter {B[:, 0].std():.3f}, own error middle {np.median(B[:, 1]):.3f}; beyond 3 own errors: {np.sum(z > 3)} of 40")
