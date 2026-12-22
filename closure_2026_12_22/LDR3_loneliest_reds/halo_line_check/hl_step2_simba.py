#!/usr/bin/env python3
"""LDR3 halo-line check, step 2a: Simba (hydrodynamic, 147 Mpc box, z = 0.19) under the lane's rule, beside UniverseMachine. Three axes, three draws of star-mass noise; one galaxy seen nine times is redrawn as one. python3 -W ignore -B hl_step2_simba.py -> hl_step2_simba.out. No real companion speed. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_sim import *; from hl_nfw import *; import h5py
def simba_all():
    """every Simba central: log star mass on DESI's scale without extra noise, log virial mass, quenched"""
    import hl_pairs as HP; X, V, d, lraw, ss, M, rv, cen, hid = HP.world("simba", 0., 7)[:9]; return d[cen], tovir(M[cen], "200c", .192), ss[cen] < -11
if __name__ == "__main__":
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); f = lambda r: "  ".join(f"{x[0]:.2f} ({x[1]:.2f})/{x[2]:.2f}" for x in r); d, M, q = simba_all(); np.savez(os.path.join(CA, "simba_centrals.npz"), lm=d, mv=M, q=q)
    P("log virial mass: median (half of the 16 to 84 per cent range) / log of the mean mass, per star mass 10.3-10.6-10.9-11.1-11.3-11.5-11.8; slope 10.6 to 11.6")
    for n, k in (("Simba, all centrals", q | True), ("Simba, quenched centrals", q), ("Simba, star-forming centrals", ~q)): P(f"   {n:46s} {f(rel(d, M, k * 1., E6))}  slope {slope(d, M, k * 1.):.2f}  number " + " ".join(str(int((k & (d >= a) & (d < b)).sum())) for a, b in zip(E6[:-1], E6[1:])))
    for no in (0., .1):
        S = joined("simba", "B", no, (7, 8, 9)); U = joined("um", "B", no)
        for n, X in (("Simba", S), ("UniverseMachine", U)):
            for m, w in (("lonely (lane's rule)", X["lone"]), ("lonely, with a companion", X["hw"])): P(f"   {n + ', ' + m + f', noise {no}':46s} {f(rel(X['lm'], X['mv'], w, E6))}  slope {slope(X['lm'], X['mv'], w):.2f}")
        g = np.unique(S["gal"][S["i"]]); P(f"   Simba: {len(g)} different counted galaxies, against {len(np.unique(U['gal'][U['i']]))} in UniverseMachine")
        rng = np.random.default_rng(1); k = S["lone"] > 0; gal = S["gal"]; G = np.unique(gal[k]); sl = []
        for b in range(200): m = np.bincount(G[rng.integers(0, len(G), len(G))], minlength=gal.max() + 1)[gal]; sl.append(slope(S["lm"], S["mv"], S["lone"] * m))
        P(f"   error of Simba's lonely slope from redrawn galaxies: {np.std(sl):.2f}")
    P(); P("the line, canonical")
    for nm in "BC":
        for no in (0., .1):
            for sim, sd in (("simba", (7, 8, 9)),) + ((("um", (7,)),) if nm == "B" else ()):
                S = joined(sim, nm, no, sd); q = line_id(S, nm, nb=60); lo = [line_id(joined(sim, nm, no, (s,)), nm)[0, 1] for s in sd] if sim == "simba" else []; P(f"{nm}, noise {no}: {sim:6s} own companions: level {np.exp(q[0, 0]):.2f} (+- {q[1:, 0].std():.2f} in ln) b {q[0, 1]:+.2f} +- {q[1:, 1].std():.2f}" + (f"   the three noise draws alone: " + " ".join(f"{x:+.2f}" for x in lo) if lo else ""))
                if sim == "simba": sg = sigma_own(1.6, 2.); q = np.array([planted(S, nm, sg, c=cvir(S["mv"]), seed=s) for s in range(4)]); P(f"               companions NFW in each halo: level {np.exp(q[:, 0].mean()):.2f} b {q[:, 1].mean():+.2f} +- {q[:, 1].std() / 2:.2f} (drawing only)")
    open(os.path.join(HC, "hl_step2_simba.out"), "w").write("\n".join(O) + "\n")
