#!/usr/bin/env python3
"""CSA1 amendment A4 (post hoc, labelled): conditional curvature of chi2 in A_L and Omega_k at the L7A / L7K best fits
(other parameters fixed: a LOWER bound on the marginal sigma), and the post-hoc tau reading against Planck 2018 low-L EE
(0.0532 +- 0.0066, the record's CO2 pin; literature, Planck's reionisation model). kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import csa1_cmb as C
out = {}
for fit, key, d in (("L7A", "Alens", 0.1), ("L7K", "omk", 0.01)):
    p = os.path.join(C.PARTS, f"fit_{fit}.json")
    if not os.path.exists(p): out[fit] = "NOT RUN"; continue
    L = C.load(f"fit_{fit}.json"); pr = dict(L["pars"]); x0 = {k: np.array(v) for k, v in C.F1A["chi2"]["nuis"].items()}
    f0 = C.f1a.PA(C.theory(**pr), x0)["PA"]; fp = dict(pr); fm = dict(pr); fp[key] += d; fm[key] -= d
    cp = C.f1a.PA(C.theory(**fp), x0)["PA"]; cm = C.f1a.PA(C.theory(**fm), x0)["PA"]
    curv = (cp - 2 * f0 + cm) / d ** 2; sig = math.sqrt(2 / curv) if curv > 0 else None
    out[fit] = dict(best=pr[key], chi2=f0, chi2_plus=cp, chi2_minus=cm, step=d, sigma_conditional=sig,
                    shift_conditional_sigma=(pr[key] - (1.0 if key == "Alens" else 0.0)) / sig if sig else None)
    print(fit, json.dumps(out[fit]), flush=True)
for fit in ("L6P", "B6P", "L7A", "B5c", "B5a"):
    p = os.path.join(C.PARTS, f"fit_{fit}.json")
    if os.path.exists(p):
        t = C.load(f"fit_{fit}.json")["pars"]["tau"]; out[f"tau_{fit}"] = dict(tau=t, chi2_lowLEE_posthoc=((t - 0.0532) / 0.0066) ** 2)
        print(fit, "tau", t, "post-hoc low-L EE chi2", ((t - 0.0532) / 0.0066) ** 2, flush=True)
out["note"] = "post hoc (A4); conditional sigmas are lower bounds. " + C.NOTE
C.dump("post_A4.json", out)
