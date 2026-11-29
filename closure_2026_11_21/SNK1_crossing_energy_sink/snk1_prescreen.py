#!/usr/bin/env python3
"""SNK1 pre-screen of the 10.45 draw (FROZEN_CRITERIA.md section 2): CLA3's linear pre-screen (cla3_drive.py prescreen,
copied) applied to this folder's snk1_nbody.py initial conditions at N_g 44, eps_c, input mass 10.45 - 0.176 = 10.274;
draws s = 0, 1, 2, ... in order, the first passing draw is the 10.45 draw. CPU only (numpy FFT); no run, no D value.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PRE_IN = (0.25, 0.35, 0.5, 0.7, 0.85); PRE_OUT = 1.15
_SRC = open(os.path.join(HERE, "snk1_nbody.py")).read(); _IC = _SRC[:_SRC.index('elif kind == "R":')].replace(
    'if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)', "")
def prescreen(T, s, lin):
    argv = sys.argv; sys.argv = ["x", "H", str(T), str(s), "44", "1", f"{lin:.3f}", "44", "0", "c3"]
    g = {"__file__": os.path.join(HERE, "snk1_nbody.py"), "__name__": "ic"}
    try: exec(_IC + "\n    pass\n", g)
    finally: sys.argv = argv
    Fc, Kk, RL, Ng, dt = g["Fc"], g["Kk"], g["RL"], g["Ng"], g["dt_"]
    W = lambda x: np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-6) ** 3, 1.0)
    prof = {f: float(np.real(np.sum(Fc * W(Kk * RL * f))) / Ng ** 3) / dt for f in PRE_IN + (PRE_OUT,)}
    ok = all(prof[f] >= 1.0 for f in PRE_IN) and prof[PRE_OUT] < 1.0
    return ok, {str(k): v for k, v in prof.items()}
# known answer: CLA3's 9.0 draws 1, 3, 6 pass and 0 fails with the same function (CLA3 draws.json)
c3 = json.load(open(os.path.join(HERE, "..", "CLA3_clumpy_dwarf_delivery", "draws.json")))["9"]
ka = {s: (prescreen(9.0, int(s), 8.824)[0], c3[s]["pre_pass"]) for s in ("0", "1", "3", "6")}
out = dict(KA_prescreen=ka, KA_ok=all(a == b for a, b in ka.values()), draws={})
for s in range(40):
    ok, prof = prescreen(10.45, s, 10.274); out["draws"][s] = dict(pass_=ok, prof=prof)
    if ok: out["first_pass"] = s; break
print(json.dumps(out, indent=1)); json.dump(out, open(os.path.join(HERE, "snk1_prescreen.json"), "w"), indent=1)
