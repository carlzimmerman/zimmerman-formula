#!/usr/bin/env python3
"""LDR3 halo-line check, step 2b: speeds of small companions inside their halo at a given halo mass, UniverseMachine against Simba, each over the NFW width of the same halo. All centrals of log star mass 10.3 to 11.8, companions at least 1.0 dex lighter and above 10^9.2, projected 30 to 300 kpc, all three axes, each host once. If the two simulations' ratios rose differently with halo mass, the lane's slope would hang on the simulation's motions, not only on its halo masses. python3 -W ignore -B hl_step2b_speeds.py <um|simba|join>. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_nfw import *; import hl_pairs as HP; HB = np.array([11.9, 12.3, 12.6, 12.9, 13.2, 13.6, 14.1])
def members(sim):
    X, V, lm, _, ss, M, rv, cen, hid, BOX, a, kpc, VH, _ = HP.world(sim, 0., 7); M = tovir(M, "200c", .192) if sim == "simba" else M.astype(float); H = np.flatnonzero(cen & (lm > 10.3) & (lm < 11.8)); J = np.flatnonzero(lm > 9.2); T = cKDTree(X[J] % BOX * (1 - 1e-7), boxsize=BOX); vol = (3 * 10 ** M[H] * MS / (4 * np.pi * over("vir", ZS) * rhoc(ZS))) ** (1 / 3) / KPC; nb = T.query_ball_point(X[H] % BOX * (1 - 1e-7), vol / kpc); n = np.array([len(x) for x in nb]); I = np.repeat(np.arange(len(H)), n); K = J[np.concatenate([np.array(x, int) for x in nb])]; k = (K != H[I]) & (lm[K] <= lm[H[I]] - 1.); I, K = I[k], K[k]; d = X[K] - X[H[I]]; d = (d - BOX * np.round(d / BOX)) * kpc; dv = V[K] - V[H[I]] + d / kpc * VH; o = []
    for ax in range(3): u = [i for i in range(3) if i != ax]; R = np.hypot(d[:, u[0]], d[:, u[1]]); k = (R > 30) & (R < 300); o.append((I[k] + ax * len(H), R[k], dv[k, ax]))
    I, R, v = (np.concatenate(x) for x in zip(*o)); np.savez(os.path.join(CA, f"mem_{sim}.npz"), i=I, R=R, v=v, mv=np.tile(M[H], 3), lm=np.tile(lm[H], 3), q=np.tile(ss[H] < -11, 3), g=np.tile(np.arange(len(H)), 3))
if __name__ == "__main__":
    if sys.argv[1] != "join": members(sys.argv[1]); sys.exit()
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); sg = sigma_own(1.6, 2.); P("per log virial mass " + " ".join(f"{x:g}" for x in HB) + "; slope: of ln ratio per dex of halo mass. rms: feels rare fast ones; middle: half of all |v| lie below it, over what a Gaussian of the NFW width has, near what the lane's line fit feels")
    def wmed(x, w): o = np.argsort(x); c = np.cumsum(w[o]); return x[o][np.searchsorted(c, .5 * c[-1])]
    for m_, F in (("rms", lambda r, w: .5 * np.log(np.average(r ** 2, weights=w))), ("middle", lambda r, w: np.log(wmed(np.abs(r), w) / .6745))):
        Y = {}
        for s in ("um", "simba"):
            D = dict(np.load(os.path.join(CA, f"mem_{s}.npz")))
            for n, u in (("all centrals", D["q"] | True), ("quenched", D["q"])):
                k = u[D["i"]]; i, R, v = D["i"][k], D["R"][k], D["v"][k]; w = 1 / np.bincount(i, minlength=len(D["mv"]))[i]; m = D["mv"][i]; r = v / sg(m, cvir(m), D["lm"][i], R); b = np.searchsorted(HB, m) - 1; g = D["g"][i]; rng = np.random.default_rng(2); q = []; B = [np.flatnonzero(b == x) for x in range(len(HB) - 1)]
                for t in range(41): c = np.ones(g.max() + 1) if t == 0 else np.bincount(rng.integers(0, g.max() + 1, g.max() + 1), minlength=g.max() + 1); q.append([F(r[z], w[z] * c[g[z]] + 1e-12) for z in B])
                q = np.array(q); e = q[1:].std(0); x = .5 * (HB[1:] + HB[:-1]); z = np.array([np.polyfit(x, y, 1, w=1 / e)[0] for y in q]); Y[s, n] = z; P(f"{m_:6s} {s:6s} {n:13s} " + " ".join(f"{np.exp(q[0, j]):.2f}+-{e[j]:.2f}" for j in range(len(e))) + f"   slope {z[0]:+.3f} +- {z[1:].std():.3f}   hosts per bin " + " ".join(str(len(np.unique(g[z_]))) for z_ in B))
        for n in ("all centrals", "quenched"): d = Y["um", n][0] - Y["simba", n][0]; e = np.hypot(Y["um", n][1:].std(), Y["simba", n][1:].std()); P(f"   {m_}, {n}: UniverseMachine less Simba {d:+.3f} +- {e:.3f} per dex of halo mass; as need goes about as speed to the fourth and lonely halos rise as star mass to the 1.1, that is {4.4 * d:+.2f} +- {4.4 * e:.2f} in b")
    open(os.path.join(HC, "hl_step2b_speeds.out"), "w").write("\n".join(O) + "\n")
