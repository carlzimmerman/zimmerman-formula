#!/usr/bin/env python3
"""AFS2 power scan (DEPARTURES D1): the frozen planted law at amplitudes A = 0.2, 0.5, 1.0 on synthetic held-out targets
(no real held-out target read), seeds as section 6. Writes power_scan.json. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json
import numpy as np
from afs2_lib import *
out = {}
for f in FEET:
    h = heldout(f); Lh = {k: h[k] for k in LEAVES}; noise = h["err"] * np.random.default_rng(20261209).standard_normal(len(h["cls"]))
    for A in (0.2, 0.5, 1.0):
        Ef = lambda L, A=A: A * sw(2 * (L["lm"] + 1)); r = test(Ef, np.zeros(len(noise)), h, f, target_t=Ef(Lh) + noise, nboot=2000, nperm=1000)
        out[f"{f}_A{A}"] = dict(D=r["D"], boot_q975=r["boot_q975"], G=r["G_real"], W=r["perm"]["W"]["q975"], X=r["perm"]["X"]["q975"], detected=bool(r["BOOT_PASS"] and r["PERM_PASS"]))
        print(f, A, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out[f"{f}_A{A}"].items()})
json.dump(out, open(os.path.join(HERE, "power_scan.json"), "w"), indent=1)
