#!/usr/bin/env python3
"""NWT29 step 1a: the KiDS side. Builds the G11a harness through NWT14's nwt14_response.py (read only) and stores what the matrix copy is checked against:
model vectors of the law, DCS1's halo and one random member of the class from the harness itself, their grades on both stacks; RAW11's D7 data and
covariance; and the jackknife replicates of RAW11's own cells with source cut 0.1, 0.2, 0.3.
    nice -n 10 python3 -B nwt29_build.py  -> cache/kids.npz (not committed), nwt29_build.out
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); N14 = os.path.join(HERE, "..", "NWT14_inverse_profile"); sys.dont_write_bytecode = True; sys.path.insert(0, N14)
from nwt14_response import *
HERE = os.path.dirname(os.path.abspath(__file__))                              # the import brings NWT14's own HERE
OUT = []
def say(s): print(s, flush=True); OUT.append(s)
def dust(Mb, r): c, R2 = nfw_pars((1 + X) * Mb, ZMOD); return X * Mb * m_nfw(np.minimum(r, R2) * c / R2) / float(m_nfw(c))
rng = np.random.default_rng(29); TH = rng.dirichlet(np.ones(8), 7) * 5.41; ED = 10 ** (-0.15 * np.arange(8, -1, -1.0)); NODES = np.arange(9.0, 12.01, 0.5)
def member(f, Mb, r):                                                       # random member of the 0.15 dex class, written straight as enclosed mass
    lg = math.log10(Mb); w = np.array([np.interp(lg, NODES, np.eye(7)[g]) for g in range(7)]); x = np.log(np.maximum(r, 1e-300) / NS["r_ta"](f, lg, "c")); return law(Mb, r, f) + Mb * np.interp(x, np.log(ED), np.r_[0, np.cumsum(w @ TH)])
ARM = {"LAW": lambda f, Mb, r: law(Mb, r, f), "DB": lambda f, Mb, r: law(Mb, r, f) + dust(Mb, r), "MEM": member}
S = dict(TH=TH)
for a, fun in ARM.items():
    for f in FOOTS:
        v = vec(build(f, m3(fun))); k = float(g_krr(v)["chi2"]); g = NS0["g_raw"](v); S[f"v_{a}_{f}"] = v; S[f"g_{a}_{f}"] = np.array([k, g["chi2"], *g["lambda"]]); say(f"harness {a:4s} {f:9s} KRR {k:.4f}  RAW11 {g['chi2']:.4f}  levels " + " ".join(f"{x:.3f}" for x in g["lambda"]))
d, C = NS0["RAW"]["D7_as_published"]; S.update(dR=d, CR=C, dK=NS["dvec"], CK=NS["COV"], IX=NS["ALLIDX"], IXR=NS0["GNS"]["ALLIDX"], INNER=np.array(NS0["GNS"]["INNER"]), hart=NS0["GNS"]["hart"](48), RR=NS["RR"])
for c in ("0.1", "0.2", "0.3"):
    i = NS0["V"].index(f"A|{c}|pt|none"); A = NS0["member"](NS0["sp"], "L"); B = NS0["member"](NS0["sp"], "Rn"); L_ = NS0["grp"](np.array(A[i]), NS0["lb"], NS0["lp"]); R_ = NS0["grp"](np.array(B[i]), NS0["rb"], NS0["rp"])
    S["reps_" + c] = NS0["GNS"]["cell_reps"](dict(SL={"x": L_}, SR={"x": R_}, NLp=NS0["NLp"], NRp=NS0["NRp"], KG=NS0["KG"]), "x", True, True)
say(f"cut 0.2 replicates equal the graded data: {np.abs(S['reps_0.2'][0] - d).max():.1e}; Hartlap factor {S['hart']:.4f}; graded indices equal {np.array_equal(S['IX'], S['IXR'])}")
np.savez(os.path.join(HERE, "cache", "kids.npz"), **S); open(os.path.join(HERE, "nwt29_build.out"), "w").write("\n".join(OUT) + "\n")
