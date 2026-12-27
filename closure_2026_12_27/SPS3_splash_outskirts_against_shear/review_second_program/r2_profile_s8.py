"""Profile of chi2 over sigma8 (others minimised) for Newton's web and SPS, both footings: checks the global minimum,
and gives d with sigma8 held at 0.811 (amplitude fixed, no freedom) as a side number. Writes r2_profile_s8.json."""
import os, sys, json
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2_shear_like as L


def prof(Rlz, s8):
    f = lambda q: sum(L.chi2_parts([s8, *q], Rlz))
    bounds = [(7.3, 8.3), (-6, 10)] + [(m - 0.15, m + 0.15) for m in L.DZ_MEAN]
    best = None
    for T0, A0 in [(7.8, 0.5), (7.3, 3.0), (8.3, 1.0), (7.5, 5.0)]:
        x0 = np.concatenate([[T0, A0], L.DZ_MEAN])
        r = minimize(f, x0, method="L-BFGS-B", bounds=bounds)
        r = minimize(f, r.x, method="Powell", bounds=bounds, options={"xtol": 1e-5, "ftol": 1e-9, "maxiter": 20000})
        if best is None or r.fun < best.fun:
            best = r
    cd, cp = L.chi2_parts([s8, *best.x], Rlz)
    return float(best.fun), float(cd), [float(v) for v in best.x]


out = {}
grid = [0.22, 0.24, 0.26, 0.28, 0.30, 0.35, 0.40, 0.50, 0.60, 0.70, 0.811]
models = {"newton": np.ones_like(L.KLZ), "canonical": L.R_on_grid("r2_R_canonical.npz"), "alt": L.R_on_grid("r2_R_alt.npz")}
for name, R in models.items():
    gs = [0.70, 0.75, 0.78, 0.80, 0.811, 0.83, 0.86] if name == "newton" else grid
    out[name] = []
    for s8 in gs:
        tot, cd, x = prof(R, s8)
        out[name].append({"s8": s8, "chi2_total": tot, "chi2_data": cd, "rest": x})
        print(name, s8, round(tot, 2), round(cd, 2), flush=True)
json.dump(out, open(os.path.join(HERE, "r2_profile_s8.json"), "w"), indent=1)
