"""SUP2 addendum A2: what form B AS ADOPTED (rule 6: the law's halo inside the third caustic R_3, the reference layout's cold share outside it) asks of N equal galaxies over N single ones. Layout: RGE1's module, read only. Two readings: each galaxy keeps its own edge (adds up, Q = 1 by construction); the system is one body of N times the mass, all on one spot (the lowest Q any spacing can give; real spacings lie between). python3 -B sup2_edge.py -> sup2_edge.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; sys.dont_write_bytecode = True; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_11_29", "RGE1_euclid_lens_rows_adopted_rule")); import rge1_layout as L
KPC = 3.0856775814913673e19; ED = np.array([100, 160, 250, 400, 630, 1000.]); XS = np.concatenate([np.geomspace(a, b, 7)[1::2] for a, b in zip(ED[:-1], ED[1:])]); ring = lambda v: (v * XS ** 2).reshape(5, 3).sum(1) / (XS ** 2).reshape(5, 3).sum(1); W = np.array([.07, .13, .22, .28, .30]); OUT = []; J = {}
def P(s): print(s, flush=True); OUT.append(s)
def dsig(M, R, top):
    """excess surface density of a round mass M(<r kpc) at R, in units of M per kpc^2, cut at top"""
    h = .02; g = lambda x: L.projector(M, x, top, 4000); out = []
    for x in R: a, b, c = g(x * np.exp(-h)), g(x), g(x * np.exp(h)); out.append((b - (c - a) / (4 * h)) / (np.pi * x * x))
    return np.array(out)
for ft in L.FOOTS:
    for lm in (10.8, 11.0, 11.2):
        for z in (.15, .27, .35):
            for N in (2, 3):
                r = {}
                for n in (1, N):
                    Y = L.layout(ft, lm + np.log10(n), z); rM = Y["rM"] / KPC; mb = 10 ** (lm + np.log10(n)); m = lambda x, Y=Y, rM=rM, mb=mb: mb * (1 + np.asarray(Y["M3"](np.asarray(x) / rM), float)); law = lambda x, Y=Y, rM=rM, mb=mb: mb * (1 + np.asarray(Y["Mph"](np.asarray(x) / rM), float)); r[n] = (ring(dsig(m, XS, 3000.)), ring(dsig(law, XS, 3000.)), Y["xset"] * rM, Y["t"])
                q, ql = (r[N][i] / (N * r[1][i]) for i in (0, 1)); w = W / r[1][0]; w = W; Q = float((w * q).sum() / w.sum()); Ql = float((w * ql).sum() / w.sum()); J[f"{ft}|{lm}|{z}|{N}"] = dict(Q=Q, no_edge=Ql, rings=q.tolist(), edge=r[1][2])
                if z == .27: P(f"{ft}, log M_b {lm} each, z {z}, N = {N}: edge R_3 of one {r[1][2]:.0f} kpc, of all {r[N][2]:.0f}; form B over the sum by ring {np.round(q, 3)}, weighted {Q:.3f}; law without an edge {np.round(ql, 3)}, {Ql:.3f}")
for ft in L.FOOTS:
    for N in (2, 3): v = [x["Q"] for k, x in J.items() if k.startswith(ft) and k.endswith(f"|{N}")]; P(f"{ft}, N = {N}: form B's lowest Q over all masses and redshifts {min(v):.3f} to {max(v):.3f}; with each galaxy keeping its own edge 1")
json.dump(J, open(os.path.join(HERE, "sup2_edge.json"), "w"), indent=0); open(os.path.join(HERE, "sup2_edge.out"), "w").write("\n".join(OUT) + "\n")
