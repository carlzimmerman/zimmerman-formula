#!/usr/bin/env python3
"""CAG2 A4 diagnostic (POST HOC, reported only): ESH1's eRASS1 x HSC clusters through the per-cluster aperture statistic.
    python3 -I cag2_d3.py   -> cag2_d3.out, cag2_d3.json
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
spec = importlib.util.spec_from_file_location("d1", os.path.join(HERE, "cag2_d1.py"))
src = open(os.path.join(HERE, "cag2_d1.py")).read(); cut = src.index("S = json.load(")
NSD = {"__file__": os.path.join(HERE, "cag2_d1.py"), "__name__": "d1lib"}; sys.argv = [sys.argv[0], ""]; exec(src[:cut], NSD)   # helper functions only
formb_M, gas_shape_M, r_delta, RG = NSD["formb_M"], NSD["gas_shape_M"], NSD["r_delta"], NSD["RG"]
CL = [c for c in json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"] if c["flag"] == "assoc" and c["MGAS500"] > 0]
ML, PB, PL, MG = [], [], [], []
for c in CL:
    z = c["cat_z"]; r5 = r_delta(c["M500WL"], c["z"], 500); R5e = c["R500_kpc"] / 1e3; mg = c["MGAS500"] * 1e11 * 10 ** 0.005 / 1e14
    Me = gas_shape_M(R5e); mg_wl = mg * float(np.interp(r5, RG, Me) / np.interp(R5e, RG, Me))
    ML.append(c["M500WL"]); PB.append(formb_M(mg, R5e, z, r5)); PL.append(formb_M(mg, R5e, z, r5, lab="N") / (0.90 * 0.157)); MG.append(mg_wl)
ML, PB, PL, MG = map(np.array, (ML, PB, PL, MG)); rng = np.random.default_rng(11); idx = rng.integers(0, len(ML), (2000, len(ML)))
out = {}
for nm, P_ in (("formB", PB), ("lcdm_baryon", PL)):
    L = math.log10(ML.sum() / P_.sum()); s = float(np.std(np.log10(ML[idx].sum(1) / P_[idx].sum(1)))); out[nm] = dict(L=L, s=s)
out["gas_over_lens_sum"] = float(MG.sum() / ML.sum()); out["n"] = len(ML)
lines = [f"A4: ESH1's {len(ML)} gas-bearing clusters, per-cluster M500WL (Okabe et al. 2025) vs prediction at r500,WL from catalogue MGAS500 (canonical, f* 0.034, h 0.672)",
         f"   form B L_S {out['formB']['L']:+.3f} +- {out['formB']['s']:.3f}; LCDM baryon test {out['lcdm_baryon']['L']:+.3f} +- {out['lcdm_baryon']['s']:.3f}; sum M_gas(<r500,WL) / sum M500WL = {out['gas_over_lens_sum']:.3f}"]
print("\n".join(lines)); open(os.path.join(HERE, "cag2_d3.out"), "w").write("\n".join(lines) + "\n"); json.dump(out, open(os.path.join(HERE, "cag2_d3.json"), "w"), indent=1)
