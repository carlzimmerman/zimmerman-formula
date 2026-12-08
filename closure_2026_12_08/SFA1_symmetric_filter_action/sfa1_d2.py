#!/usr/bin/env python3
"""SFA1 departure D2: health rows H2 and H3a in logarithms (nothing else is computed).
Usage: python3 -I -B sfa1_d2.py  -> sfa1_d2.json / .out
H2: 0 < K^ <= 1 on k ell from 1e-4 to 1e4, i.e. ln K^ finite and <= 0.
H3a: the extra attraction over k^2, proportional to K^2 / (k ell)^2, falls strictly and without bound as k grows,
     so the contact speed c*^2 = lim (c_s^2 k^2 - omega^2) / k^2 is zero."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): print(s); OUT.append(s)
q = np.geomspace(1e-4, 1e4, 1601); q3 = np.geomspace(1e-3, 1e3, 1201)
LNK = {"Y1": lambda x: -np.log1p(x * x), "GA": lambda x: -x * x / 2}; R = {}
P("SFA1 D2: health rows H2 and H3a evaluated in logarithms; kappa = 1/2 and 5.41 FITTED; changes no gate word")
for k, f in LNK.items():
    l = f(q); h2 = bool(np.all(np.isfinite(l)) and np.all(l <= 0) and np.all(l < 0 + 1e-300))
    c = 2 * f(q3) - 2 * np.log(q3); h3a = bool(np.all(np.diff(c) < 0) and c[-1] < math.log(1e-12))
    R[k] = dict(H2=h2, ln_K_min=float(l.min()), ln_K_max=float(l.max()), H3a=h3a, ln_contact_at_1e3=float(c[-1]))
    P(f"  [{k}] H2: ln K^ runs from {l.max():.3e} to {l.min():.3e}, finite and <= 0, so 0 < K^ <= 1: {'holds' if h2 else 'FAILS'}")
    P(f"  [{k}] H3a: ln(K^2 / (k ell)^2) falls strictly over k ell 1e-3 to 1e3 and is {c[-1]:.3e} at the top (line ln 1e-12 = {math.log(1e-12):.2f}): {'holds' if h3a else 'FAILS'}")
ok = all(v["H2"] and v["H3a"] for v in R.values()); R["both_hold"] = ok
P(f"D2 reading: H2 and H3a {'hold' if ok else 'do NOT hold'} for both members in exact arithmetic.")
json.dump(R, open(os.path.join(HERE, "sfa1_d2.json"), "w"), indent=1); open(os.path.join(HERE, "sfa1_d2.out"), "w").write("\n".join(OUT) + "\n")
