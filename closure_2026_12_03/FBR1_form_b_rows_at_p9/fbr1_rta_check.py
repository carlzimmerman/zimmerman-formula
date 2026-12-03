#!/usr/bin/env python3
"""FBR1 A4 second route: r_ta for five lens masses read off the layout itself (the smallest x where the cold mass
reaches X, by bisection on rgk1_layout_eval.M3) against the layout's stored x_ta. Adopts nothing."""
import importlib.util, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RGK = os.path.join(HERE, "..", "..", "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
spec = importlib.util.spec_from_file_location("E", os.path.join(RGK, "rgk1_layout_eval.py")); E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout.npz")); LMG, ZG = L["LMG"], L["ZG"]; zi = int(np.argmin(np.abs(ZG - 0.3)))
G, MS, MPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e22; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
worst = 0.0
for fi, f in enumerate(L["foots"]):
    for lg in (10.0, 10.5, 10.8, 11.0, 11.5):
        i = int(np.argmin(np.abs(LMG - lg))); p = {k: float(L[k][fi, 0, i, zi]) for k in E.KEYS}
        lo, hi = 1e-3, 3 * p["xta"]
        for _ in range(200):
            m = math.sqrt(lo * hi); lo, hi = (m, hi) if float(E.M3(p, m)) < p["X"] * (1 - 1e-12) else (lo, m)
        rel = abs(hi / p["xta"] - 1); worst = max(worst, rel)
        rM = math.sqrt(G * 10 ** LMG[i] * MS / A0[str(f)]) / MPC
        print(f"{f} log M {LMG[i]:.2f} z {ZG[zi]}: x_ta stored {p['xta']:.6f}, reached {hi:.6f} (rel {rel:.1e}); r_ta {p['xta'] * rM:.3f} Mpc")
print(f"max rel {worst:.1e} -> {'PASS' if worst < 1e-6 else 'FAIL'}")
