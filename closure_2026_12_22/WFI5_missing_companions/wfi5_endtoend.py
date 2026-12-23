"""WFI5, thought of afterwards: does the whole way of counting on the sky (weights for pairs and hosts, isolation with redshifts missing in crowded places) give the count that the simulation's way gives?
Real measured galaxies stand for a complete world. Once redshifts are taken away by crowding and brightness, as in DESI; once 19.6 per cent at random, as in the box. Same measure; ratio wanted 1.
Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import os
import numpy as np, wfi5_lib as L, wfi5_check as K
OUT = []; ND = 3


def say(t): print(t, flush=True); OUT.append(t)


def company(S, hw):
    """weighted hosts and net companions per class (all, red) and ring"""
    a, n = np.zeros((2, 9, 5)), np.zeros((2, 9))
    for si, s in enumerate(L.SM):
        H = S[s]; X = L.net(L.counts(H)); w = H["wh"] if hw else np.ones(len(H["h"])); c = np.digitize(H["lm"], L.MB) - 1
        for r, u in enumerate((H["iso"], H["iso"] & H["red"])):
            for i in range(3): k = u & (c == i); a[r, 3 * si + i] = (w[k, None] * X[k]).sum(0); n[r, 3 * si + i] = w[k].sum()
    return a, n


if __name__ == "__main__":
    W = L.cached("world", L.world); P = L.cached("ptab", None); R = {"desi": [], "desi, hosts not weighted": [], "box": []}
    for d in range(ND):
        V = K.fake(W, P, 0.); Q = L.ptable(V, seed=20 + d); S = {s: L.sky(V, Q, s) for s in L.SM}; R["desi"].append(company(S, True)); R["desi, hosts not weighted"].append(company(S, False))
        V["ms"] = np.random.default_rng([31, d]).random(len(V["z"])) < L.MEAS; Q = dict(own=np.full(63, L.MEAS), g=np.ones((len(L.SE) - 1, len(L.CG) - 1)), p2=np.full((len(L.SE) - 1, len(L.CG) - 1), L.MEAS)); S = {s: L.sky(V, Q, s) for s in L.SM}; R["box"].append(company(S, True)); print(d, flush=True)
    Z = {"IN": ([0, 1], range(9)), "HEAVY": ([0, 1, 2, 3, 4], (2, 5, 8)), "OUT": ([4], (0, 3, 6)), "all rings, below 11.2": ([0, 1, 2, 3, 4], (0, 1, 3, 4, 6, 7))}
    for nm in ("desi", "desi, hosts not weighted"):
        for r, lab in enumerate(("all", "red")):
            t = []
            for z, (rg, cl) in Z.items():
                v = []
                for d in range(ND): (a, n), (b, m) = R[nm][d], R["box"][d]; cl = list(cl); E = b[r][cl] / m[r][cl][:, None] * n[r][cl][:, None]; v.append(np.log(a[r][cl][:, rg].sum() / E[:, rg].sum()))
                t.append(f"{z} {np.mean(v):+.3f} +- {np.std(v, ddof=1) / ND ** .5:.3f}")
            say(f"redshifts lost as in {nm} over lost at random, ln company, {lab} hosts: " + "; ".join(t))
    open(os.path.join(L.HERE, "wfi5_endtoend.out"), "w").write("\n".join(OUT) + "\n")
