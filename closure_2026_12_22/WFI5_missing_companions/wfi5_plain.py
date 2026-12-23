"""WFI5, thought of afterwards: the plain count of all targets less background reads higher than the count with redshifts (wfi5_after.out part 1). How much of that is a loss?
Exact split, host by host: all targets = companions counted with redshifts (weighted, within 1500 km/s) + what the weights do not put back (a1) + weighted targets whose KNOWN redshift lies outside 1500 km/s.
The third part cannot be companions; it need not be 0 after taking off the far ring (structure further along the line of sight, survey edges).
The same split on made-up skies (real measured galaxies as a complete world, some marked "no redshift" by us): a1 is wanted at 0 there. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import os
import numpy as np, wfi5_lib as L, wfi5_check as K, wfi5_main as M
OUT = []; ND = 2; NB = 60


def say(t): print(t, flush=True); OUT.append(t)


def split(S, red, cl, rg):
    """(a1, known elsewhere, both) over the weighted count with redshifts; first real, then redraws of hosts"""
    a = np.zeros((4, NB + 1))
    for si, s in enumerate(L.SM):
        H = S[s]; k = np.flatnonzero(H["iso"] & (H["red"] if red else True) & np.isin(3 * si + np.digitize(H["lm"], L.MB) - 1, cl)); m = np.vstack([np.ones(len(k)), np.random.default_rng([1, si]).poisson(1., (NB, len(k)))]) * H["wh"][k]
        for q, x in enumerate((H["T"], H["NA"] - H["T"] - H["NM"], H["NA"] - H["NM"], H["NM"])): a[q] += m @ L.net(x[k])[:, rg].sum(1)
    return a[:3] / a[3]


if __name__ == "__main__":
    W = L.cached("world", L.world); P = L.cached("ptab", None); X = {"real sky": {s: L.cached("sky_" + s, None) for s in L.SM}}
    for d in range(ND): V = K.fake(W, P, 0.); Q = L.ptable(V, seed=40 + d); X[f"made-up sky {d + 1}, nothing lost"] = {s: L.sky(V, Q, s) for s in L.SM}
    for r, S in X.items():
        for red, nm in ((True, "red"), (False, "all")):
            for z, (rg, cl) in M.ZR.items(): v = split(S, red, list(cl), rg); e = v[:, 1:].std(1); say(f"{r}, {nm} hosts, {z}, over the count with redshifts: not put back by the weights {v[0, 0]:+.3f} +- {e[0]:.3f}; redshift known and elsewhere {v[1, 0]:+.3f} +- {e[1]:.3f}; both (the plain surplus) {v[2, 0]:+.3f} +- {e[2]:.3f}")
    say("information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED"); open(os.path.join(L.HERE, "wfi5_plain.out"), "w").write("\n".join(OUT) + "\n")
