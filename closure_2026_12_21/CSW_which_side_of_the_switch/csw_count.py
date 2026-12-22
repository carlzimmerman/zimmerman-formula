#!/usr/bin/env python3
"""CSW (c8755525eb) step 0: speed v200 of every cluster in the joint fit's non-KiDS rows against the switch f v*(z), from CFF1's stored
baryon masses (lg baryons inside the record's fair-share radius, x) and redshifts. -> csw_count.json / .out. Adopts nothing. kappa = 1/2 FITTED."""
import json, os, sys, math
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint")); import jnt2_common as J
T = {p: json.load(open(os.path.join(UP, "CFF1_any_baryon_function", "tmp", f"tab_{p}.json"))) for p in ("HSC", "PTD", "S5")}
X = 5.41; F = (0.5, 0.75, 1.0, 6.41 / 5.41, 1.5, 2.0, 3.0); H = lambda z: J.H0 * J.E(z); v200 = lambda x, z: (10 * J.G * H(z) * (1 + X) * 10 ** x * J.MSUN) ** (1 / 3) / 1e3
vL = lambda x, ft: (J.G * J.A0[ft] * 10 ** x * J.MSUN) ** 0.25 / 1e3 if hasattr(J, "A0") else (J.G * {"canonical": 9.3603e-11, "alt": 1.1312e-10}[ft] * 10 ** x * J.MSUN) ** 0.25 / 1e3
S = {n: [(x, z) for x, z in zip(T["PTD"][f"{n}|0.672"]["x"], T["PTD"][f"{n}|0.672"]["z"]) if x is not None] for n in ("LoCuSS", "CCCP", "CLASH", "XXL")}
S["SPT"] = [(x, z) for x, z in zip(T["S5"]["SPT|0.672"]["x"], T["S5"]["SPT|0.672"]["z"]) if x is not None]
S["eFEDS 2e14"] = [(T["S5"]["eFEDS_2e+14|0.672"]["x"], 0.35)]; S["eFEDS 5e13"] = [(T["S5"]["eFEDS_5e+13|0.672"]["x"], 0.35)]
E1 = json.load(open(os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_grade.json"))) if os.path.exists(os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_grade.json")) else None
S["HSC (z at bin centre)"] = [(x, z) for b, z in (("H_z1", 0.2), ("H_z2", 0.4), ("H_z3", 0.65)) for x in T["HSC"][f"G0|0.672|{b}"]["x"] if x is not None]
out = {}; L = []
for ft in ("canonical", "alt"):
    for n, c in S.items():
        r = np.array([v200(x, z) / J.vstar_kms(ft, z) for x, z in c]); v = np.array([vL(x, ft) for x, z in c]); k = {f"{f:.4g}": int((r <= f).sum()) for f in F}
        out[f"{ft}|{n}"] = dict(n=len(c), v_over_vstar=[float(r.min()), float(np.median(r)), float(r.max())], below=k, law_speed=[float(v.min()), float(np.median(v)), float(v.max())])
        s = f"[{ft}] {n:22s} n {len(c):3d}: v200 / v*(z) {r.min():.2f} / {np.median(r):.2f} / {r.max():.2f}; below f v*: " + ", ".join(f"{a}: {b}" for a, b in k.items()) + f"; law speed {v.min():.0f} to {v.max():.0f} km/s"; print(s); L.append(s)
json.dump(out, open(os.path.join(HERE, "csw_count.json"), "w"), indent=1); open(os.path.join(HERE, "csw_count.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
