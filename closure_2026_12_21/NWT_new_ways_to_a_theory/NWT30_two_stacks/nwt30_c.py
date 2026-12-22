#!/usr/bin/env python3
"""NWT30 part C (information; run only after WORDS.md was committed): form B, the law alone and the law plus DCS1's halo on 48 points against the two estimators
chosen in WORDS.md (F, J), and the known grades returned first. Model vectors come from the G11a harness (read only) and were made for W10's masses and neighbours.
    nice -n 10 python3 -B nwt30_c.py  -> nwt30_c.out / .json.   G11a stays FAILS whatever comes out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "NWT14_inverse_profile")]; sys.dont_write_bytecode = True
from nwt14_response import build, vec, g_krr, NS0, M3_BASE, FOOTS
import nwt30_lib as N
np = N.np; OUT = []; RES = {}; IX = N.IX; HF = 150 / 199; LINE = 73.68
def P(s=""): print(s, flush=True); OUT.append(s)
K = np.load(os.path.join(HERE, "..", "NWT29_joint_lenses", "cache", "kids.npz")); assert np.array_equal(K["IX"], IX)
M = {(a, f): K[f"v_{k}_{f}"] for a, k in (("law alone", "LAW"), ("law + DCS1 halo", "DB")) for f in FOOTS}
for f in FOOTS: M[("form B", f)] = vec(build(f, M3_BASE))
F = N.Est("V8", "mix"); J = N.Est("V8_om", "mix", "VrU_om", m="tomo"); PUBC = N.CP
def diag(e): return np.outer(e.sh, e.sh) * N.RP
SETS = [("published (B21), its covariance", N.dP, PUBC, 1.0), ("F, own jackknife", F.d, F.CJ, HF), ("F, own shape noise", F.d, diag(F), 1.0), ("J, own jackknife", J.d, J.CJ, HF), ("J, own shape noise", J.d, diag(J), 1.0), ("RAW11 without D8, jackknife", N.Est("W", "pt", "Wr1", True).d, N.Est("W", "pt", "Wr1", True).CJ, HF)]
GR = [("0.08-0.13", (3, 4)), ("0.15-0.25", (5, 6)), ("0.28-0.45", (7, 8)), ("0.5-1.1", (9, 10, 11)), ("1.3-2.7", (12, 13, 14))]
P("known grades returned: " + "; ".join(f"{a} {f} {float(g_krr(M[a, f])['chi2']):.1f}" for a in ("form B", "law alone", "law + DCS1 halo") for f in FOOTS))
P(f"chi2 on 48 points, no free number, 1 per cent line {LINE}; beside it log10(data / model) in dex by radius (weighted, four lens bins together)")
for f in FOOTS:
    P(f"\n{f}" + " " * (52 - len(f)) + "   ".join(g for g, _ in GR))
    for a in ("form B", "law alone", "law + DCS1 halo"):
        m = M[a, f]
        for n, d, Cv, h in SETS:
            r = (d - m)[IX]; c = float(h * r @ np.linalg.solve(Cv[np.ix_(IX, IX)], r)); g = []
            for _, q in GR: i = [b * 15 + x for b in range(4) for x in q]; w = m[i] / np.diag(Cv)[i]; g.append(float(np.log10((w @ d[i]) / (w @ m[i]))))
            P(f"  {a:16s} {n:32s} {c:7.1f}  " + "      ".join(f"{x:+.3f}" for x in g)); RES[f"{a}|{f}|{n}"] = dict(chi2=c, dex=g)
P("\nInformation only: G11a is graded on the published profile and stays FAILS.")
json.dump(RES, open(os.path.join(HERE, "nwt30_c.json"), "w"), indent=1); open(os.path.join(HERE, "nwt30_c.out"), "w").write("\n".join(OUT) + "\n")
