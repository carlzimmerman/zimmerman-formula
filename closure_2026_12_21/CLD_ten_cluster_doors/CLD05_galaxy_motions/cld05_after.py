#!/usr/bin/env python3
"""CLD05 after the fact (nothing here changes a word): the 21 pointed clusters one by one, clipped gapper dispersion against the mass of the source tables, no mock correction.   python3 -I cld05_after.py SCRATCHDIR"""
import math, os, sys; sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cld05_lib as E, cld05_e2e as M
from colossus.cosmology import cosmology; from colossus.halo import concentration, mass_defs
d, cov, s, _, _ = M.sample(sys.argv[1], 1.0, "X-COP+LoCuSS+CCCP"); p = d.p; cell = "canonical|0.672"; sp, R = d.sig(cell), p[cell][:, 2].copy(); cosmology.setCosmology("r", dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96))
for i in s: z, m = p["z"][i], p["Mref"][i] * .7; a, b, _ = mass_defs.changeMassDefinition(m, concentration.concentration(m, "500c", z, model="diemer19"), z, "500c", "200c"); sp[i] = E.sig_E08(a / .7, .7 * math.sqrt(.3 * (1 + z) ** 3 + .7)); R[i] = b / .7 / 1e3 * p[cell][i, 5]
q = [(p["set"][i], p["name"][i], E.clip(t[0], t[1]), sp[i]) for i, t in zip(s, d.items(cell, s, cov, sp=sp, R=R)) if t is not None and len(t[0]) >= 8]; q = [a for a in q if a[2] is not None]
o = "; ".join(f"{n} {10 ** c[0] * u:.0f} ({c[0] / E.ALPHA:+.2f} +- {c[1] / E.ALPHA:.2f}, n {c[2]})" for _, n, c, u in q); r = {k: [a[2][0] / E.ALPHA for a in q if a[0] == k] for k in ("X-COP", "LoCuSS", "CCCP")}
o = "sigma in km/s (lg dynamical / table mass, raw): " + o + "\nmean raw offset: " + ", ".join(f"{k} {np.mean(v):+.3f} +- {np.std(v, ddof=1) / math.sqrt(len(v)):.3f} (n {len(v)})" for k, v in r.items() if len(v) > 1); print(o); open(os.path.join(HERE, "cld05_after.out"), "w").write(o + "\n")
