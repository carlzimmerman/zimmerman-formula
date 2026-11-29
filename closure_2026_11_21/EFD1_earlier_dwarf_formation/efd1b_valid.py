#!/usr/bin/env python3
"""EFD1 AMENDMENTS.md A1: validity of the boosted forest build per amplitude: fs_exp = 1 - sum(W_M M_ta) / rho_m of the boosted
halo model at all 12 forest redshifts on both footings (valid if >= 0.10 everywhere); also the boosted / plain sigma(M) on the
model's mass grid at 1e8, 1e9, 1e10, 1e11, 1e12 Msun/h (reported). Tables only (no box).
  nice -n 19 python3 -s -E -B efd1b_valid.py -> efd1b_valid.json / .out
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import efd1_lib as BL
X = BL.X; DES = json.load(open(os.path.join(HERE, "efd1_design.json"))); KB = DES["k_b"]; OUT = []; RES = dict(lane="EFD1", threshold=0.10, amps={})
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
for nm in ("A0", "A1", "A2", "A3"):
    A = 0.0 if nm == "A0" else DES["A"][nm]; fs = {}
    for z in X.ZB:
        with BL.boosted(A, KB): t = BL.tables(z, {"R": ("R", 0, "main")})
        for ft in X.FOOTS:
            T = t[ft]; fs[f"{ft}|{z}"] = 1.0 - float(np.sum(T["W"] * T["Mta"])) / T["RHO"]
    LM, rr = BL.sigma_ratio_check(A, KB) if A > 0 else (None, None)
    sr = {f"1e{e}": float(np.interp(e, LM, rr)) for e in (8, 9, 10, 11, 12)} if A > 0 else {}
    mn = min(fs.values()); ok = mn >= 0.10
    RES["amps"][nm] = dict(A=A, fs_exp=fs, min_fs_exp=mn, valid=bool(ok), sigma_ratio_on_grid=sr)
    P(f"{nm} (A {A:.4f}): fs_exp min {mn:.4f} (z 2.2 {fs['canonical|2.2']:.4f}, 3.0 {fs['canonical|3.0']:.4f}, 4.4 {fs['canonical|4.4']:.4f}) -> {'VALID' if ok else 'NOT VALID'}"
      + (f"; sigma ratio at 1e8 / 1e9 / 1e10 / 1e11 / 1e12 Msun/h: " + " / ".join(f"{v:.3f}" for v in sr.values()) if sr else ""))
json.dump(RES, open(os.path.join(HERE, "efd1b_valid.json"), "w"), indent=1)
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "efd1b_valid.out"), "w").write("\n".join(OUT) + "\n")
