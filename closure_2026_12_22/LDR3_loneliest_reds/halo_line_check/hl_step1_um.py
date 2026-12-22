#!/usr/bin/env python3
"""LDR3 halo-line check, step 1: halo mass against star mass of lonely quenched galaxies in UniverseMachine, and the line that follows if companions simply trace NFW halos of those masses. python3 -W ignore -B hl_step1_um.py -> hl_step1_um.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_nfw import *
if __name__ == "__main__":
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); C = dict(np.load(os.path.join(CA, "um_centrals.npz")))
    for no in (0., .1):
        S = simx("B", no); w = {"all quenched centrals": S["cen"] * 1., "biggest within 1 Mpc, quenched": S["lbg"] * 1., "lonely (lane's rule)": S["lone"], "lonely, with a companion (counted)": S["hw"]}
        P(f"extra noise {no} dex. log virial mass: median (half of the 16 to 84 per cent range) / log of the mean mass, per star mass 10.3-10.6-10.9-11.1-11.3-11.5-11.8; slope of log halo on log star mass, 10.6 to 11.6")
        if no == 0:
            q = C["ss"] < -11
            for n, k in (("all centrals", q | True), ("star-forming centrals", ~q)): r = rel(C["lm"], C["mv"].astype(float), k * 1., E6); P(f"   {n:36s} " + "  ".join(f"{x[0]:.2f} ({x[1]:.2f})/{x[2]:.2f}" for x in r) + f"  slope {slope(C['lm'], C['mv'].astype(float), k * 1.):.2f}")
        for n in w: r = rel(S["lm"], S["mv"], w[n], E6); P(f"   {n:36s} " + "  ".join(f"{x[0]:.2f} ({x[1]:.2f})/{x[2]:.2f}" for x in r) + f"  slope {slope(S['lm'], S['mv'], w[n]):.2f}")
        k = (S["lone"] > 0); P(f"   satellites among the lonely: {np.average(~S['cen'][k], weights=S['lone'][k]) * 100:.1f} per cent, among the counted {np.average(~S['cen'][S['hw'] > 0], weights=S['hw'][S['hw'] > 0]) * 100:.1f}")
    P(); P("the line: ln(need / held) = a + b (log star mass - 11), canonical; level = exp(a). Errors from 16 redraws of hosts, or the spread of 6 drawings")
    for nm in "BC":
        for no in (0., .1):
            S = simx(nm, no); q = fitline(S, nm, nb=16); P(f"{nm}, noise {no}: the simulation's own companions           level {np.exp(q[0, 0]):.2f} b {q[0, 1]:+.2f} +- {q[1:, 1].std():.2f}"); npf = profile_left(nm, S)
            for n, sg in [("NFW halos, one companion profile for all", sigma(npf))] + ([] if no else [("  the same, orbits +0.3", sigma(npf, .3)), ("  the same, orbits -0.3", sigma(npf, -.3)), ("  the same, own stars on top", sigma(npf, 0., 1.))]) + [("NFW halos, companions NFW in each", sigma_own(1.6, None))] + ([] if no else [("  fading beyond 2 virial radii", sigma_own(1.6, 2.)), ("  fading beyond 1.3 virial radii", sigma_own(1.6, 1.3)), ("  as tight as the halo, 1.3", sigma_own(1., 1.3))]):
                q = np.array([planted(S, nm, sg, seed=s) for s in range(6)]); P(f"{nm}, noise {no}: {n:42s}   level {np.exp(q[:, 0].mean()):.2f} b {q[:, 1].mean():+.2f} +- {q[:, 1].std() / 6 ** .5:.2f}")
            if no == 0.:
                sg = sigma_own(1.6, 2.); a, b = np.polyfit(S["lm"][S["hw"] > 0] - 11, S["mv"][S["hw"] > 0], 1, w=np.sqrt(S["hw"][S["hw"] > 0])); rng = np.random.default_rng(3)
                for s_ in (0.5, 0.75, 1., 1.25, 1.5, 1.75): m = b + s_ * (S["lm"] - 11) + .26 * rng.standard_normal(len(S["lm"])); q = np.array([planted(S, nm, sg, mv=m, c=cvir(m), seed=s) for s in range(4)]); P(f"{nm}: halo mass 10^{b:.2f} at 10^11 rising as star mass to the {s_:.2f}, scatter 0.26, companions NFW in each: level {np.exp(q[:, 0].mean()):.2f} b {q[:, 1].mean():+.2f} +- {q[:, 1].std() / 2:.2f}")
    open(os.path.join(HC, "hl_step1_um.out"), "w").write("\n".join(O) + "\n")
