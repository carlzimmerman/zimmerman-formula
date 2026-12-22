#!/usr/bin/env python3
"""LDR3 halo-line check, step 1b: why the simulation's own line is steeper than NFW halos of the same masses. Pairs are split by true distance. python3 -W ignore -B hl_step1b_parts.py -> hl_step1b_parts.out. UniverseMachine only; no real companion speed. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_nfw import *; from hl_sim import *
if __name__ == "__main__":
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); S = joined("um", "B", 0.); S["v"] = None; x = S["r3"] / S["rv"][S["i"]]; lm = S["lm"][S["i"]]; w = weights(S); k = S["R"] < 300
    P("where the companions between 30 and 300 kpc truly are, share of the weight, per star mass 10.3-10.6-10.9-11.1-11.3-11.8")
    for n, u in (("inside the virial radius", x < 1), ("1 to 3 virial radii", (x >= 1) & (x < 3)), ("farther", x >= 3)): P(f"   {n:26s} " + " ".join(f"{np.average(u[z], weights=w[z]):.2f}" for a, b in zip(EB[:-1], EB[1:]) if (z := k & (lm >= a) & (lm < b)).any()))
    P("   share within 1000 km/s of those farther than 3 virial radii: " + " ".join(f"{np.average(np.abs(S['dv'][z]) < 1000, weights=w[z]):.2f}" for a, b in zip(EB[:-1], EB[1:]) if (z := k & (x >= 3) & (lm >= a) & (lm < b)).any()))
    def show(n, X): q = line_id(X, "B", nb=12); P(f"{n:66s} level {np.exp(q[0, 0]):.2f} b {q[0, 1]:+.2f} +- {q[1:, 1].std():.2f}")
    show("all pairs, as the lane has them (made again here)", S); npf = places(S, weights(S)); c = cvir(S["mv"])
    for n, u in (("only companions inside the virial radius, own speeds", x < 1), ("only companions inside 3 virial radii, own speeds", x < 3)): show(n, pairs_only(S, u))
    sg = sigma(npf); rng = np.random.default_rng(4); s = np.hypot(sg(S["mv"][S["i"]], c[S["i"]], lm, S["R"]), ZERR["B"]); g = rng.standard_normal(len(s)) * s
    show("inside: NFW speeds; the rest: own speeds", dict(S, dv=np.where(x < 1, g, S["dv"]))); show("inside 3 virial radii: NFW speeds; the rest: own", dict(S, dv=np.where(x < 3, g, S["dv"]))); show("only inside the virial radius, NFW speeds", pairs_only(dict(S, dv=g), x < 1)); show("inside: own; the rest: spread evenly over +-2000 km/s", dict(S, dv=np.where(x < 1, S["dv"], rng.uniform(-WW, WW, len(s)))))
    open(os.path.join(HC, "hl_step1b_parts.out"), "w").write("\n".join(O) + "\n")
