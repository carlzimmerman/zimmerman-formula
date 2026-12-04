#!/usr/bin/env python3
"""TAE1 DEPARTURES D1, size of the projection error on a hard-edge reading: CRL1's reading M (H) regraded with its
two-halo ESD at 0.5-2.7 Mpc taken from the converged direct projection (route C, tae1_check4.json) instead of KRR1's
esd_2h (route A). Information for D1 only.
  nice -n 17 python3 -I -B tae1_d1.py   -> tae1_d1.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
CJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "CRL1_correlated_component_g11a", "crl1.json")))
KJ = json.load(open(os.path.join(HERE, "tae1_check4.json")))
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool))
RR = NS["RR"]; sel = (RR >= 0.5) & (RR <= 2.7); OUT = []
sP9 = {f: (0.8271 / NS["SIG8"][f]) ** 2 for f in NS["FOOTS"]}
for f in NS["FOOTS"]:
    comp = NS["components"]("B", f, 3, "central", "R6cX"); fc = [x["f_cnt"] for x in CJ["budget"][f]]
    SA = [sP9[f] * (1 - fc[i]) * c["a2"] for i, c in enumerate(comp)]; SC = [s.copy() for s in SA]
    for i in range(4):
        row = [r for r in KJ["rows"][f] if r["bin"] == i + 1 and r["exclusion"] == "r_ex"][0]
        assert np.allclose(row["R"], RR[sel]) and np.allclose(row["A_esd2h"], SA[i][sel], rtol=1e-9)
        SC[i][sel] = np.array(row["C_direct"])
    gA = NS["grade"](np.concatenate([c["base"] + c["a1"] + s + 0.013 * c["host"] for c, s in zip(comp, SA)]))
    gC = NS["grade"](np.concatenate([c["base"] + c["a1"] + s + 0.013 * c["host"] for c, s in zip(comp, SC)]))
    s = (f"[{f}] H with route A (CRL1 M): G1M {gA['G1M']['logA']:+.4f} G3M {gA['G3M']['logA']:+.4f} chi2 {gA['chi2']:.2f}; "
         f"with route C at 0.5-2.7 Mpc: G1M {gC['G1M']['logA']:+.4f} G3M {gC['G3M']['logA']:+.4f} chi2 {gC['chi2']:.2f} -> "
         f"{'PASSES' if gC['pass_'] else 'FAILS'}; shift G1M {gC['G1M']['logA'] - gA['G1M']['logA']:+.4f}, G3M {gC['G3M']['logA'] - gA['G3M']['logA']:+.4f} dex")
    OUT.append(s); print(s, flush=True)
open(os.path.join(HERE, "tae1_d1.out"), "w").write("\n".join(OUT) + "\n")
