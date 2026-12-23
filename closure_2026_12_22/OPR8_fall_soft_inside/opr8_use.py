"""OPR8: what the pairs of the replay look like to the push: share of overlapping halos and of cells without a two-body solution, ring by ring, and the median strength of the push over MGP1's at the same stiffness. Start places of MGP1's true pairs (no push applied). python3 -B opr8_use.py -> opr8_use.out"""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(HERE) + "/MGP1_many_galaxy_pairs"]
from mgp1_lib import np, truepairs, menc, m6, A0, RG; from opr8_push import push, mterm; T = truepairs(); d = np.sqrt((T["r"] ** 2).sum(1)); b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; M1, M2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); L = [f"true pairs by distance {RG.tolist()} kpc; median ordinary mass {np.median(b1):.2g}, extra mass inside d {np.median((M1-b1)[d<500]):.2g} Msun"]
for f in ("canonical", "alt"):
    for t in (.5, .8, .95):
        for mu in (2, 3.5, 6.3, 10, 16):
            p, ov, E, r, h1, h2 = push(d, b1, b2, M1 - b1, M2 - b2, m6(b1, f), m6(b2, f), mterm(b1, t, f, mu), mterm(b2, t, f, mu), A0[f], mu, t, None, "soft", True); k = [(d >= a) & (d < b) for a, b in zip(RG[:-1], RG[1:])]; g = lambda v, F=np.mean: " ".join(f"{F(v[q]):.2f}" for q in k)
            L.append(f"{f:9s} theta {t:4g} mu_out {mu:4g}: halos overlap {g(ov)}; no two-body solution {g(E)}; push over MGP1's {g(r, np.median)}; push over the whole pull {g(p / (M1 + M2), np.median)}; held charge over baryons {g(h1, np.median)}")
print("\n".join(L)); open(HERE + "/opr8_use.out", "w").write("\n".join(L) + "\n")
