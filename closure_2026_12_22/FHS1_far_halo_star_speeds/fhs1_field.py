#!/usr/bin/env python3
"""FHS1 step 0 (theory only, no data): the pull of each model on the outer halo, tabulated.
- form B inside the third caustic: RAW1's no-field line with census baryons (raw1_model.g_model 'FW_census');
- form B outside it (Rule 6): the same line times XJ1's exact-junction mass ratio (xj1_mw.py's case "exact, third caustic");
- H: DESI's published NFW; N: Newton with the census baryons.
Writes fhs1_field.json (r in kpc, g in m/s^2) and fhs1_field.out.   python3 -I -B fhs1_field.py
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_12", "RAW1_halo_stars_direct"))
import raw1_model as MOD
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}; exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
LMB = math.log10(6.681e10); KPC = MOD.KPC; OUT = []
def P(s): print(s); OUT.append(s)
r = np.logspace(1.0, 4.0, 1201); RES = dict(lane="FHS1", part="field", r_kpc=r.tolist(), g={}, R3_kpc={})
Vc = lambda g, q: math.sqrt(float(np.exp(np.interp(math.log(q), np.log(r), np.log(g)))) * q * KPC) / 1e3
SHOW = (60, 80, 90, 100, 120, 150, 200)
for ft in ("canonical", "alt"):
    X, xs, xta, xf, rM = NS["halo"](ft, LMB, 0.0); pc, M3, inf = NS["profile_E"](ft, LMB, 0.0, "k3"); x = r * 3.0857e19 / rM
    ratio = np.array([1.0 if a <= inf["xset"] else (1.0 + float(M3(a))) / (1.0 + float(min(NS["Mph"](a), X))) for a in x])
    g = MOD.g_model(r, "FW_census", ft); RES["R3_kpc"][ft] = float(inf["xset"] * rM / 3.0857e19)
    RES["g"][f"B_{ft}"] = (g * ratio).tolist(); RES["g"][f"law_{ft}"] = g.tolist()
    P(f"[{ft}] R_3 {RES['R3_kpc'][ft]:.1f} kpc; circular speed with Rule 6 at {SHOW}: " + " ".join(f"{Vc(g * ratio, q):.1f}" for q in SHOW) + "; law everywhere: " + " ".join(f"{Vc(g, q):.1f}" for q in SHOW))
    P(f"[{ft}] enclosed mass at 80 kpc {float(MOD.M_of_g(MOD.g_model(80.0, 'FW_census', ft), 80.0)) / 1e11:.4f}e11 Msun (RAW1 prints 5.691 / 6.218)")
for m in ("H", "N"):
    g = MOD.g_model(r, m); RES["g"][m] = g.tolist(); P(f"[{m}] circular speed at {SHOW}: " + " ".join(f"{Vc(g, q):.1f}" for q in SHOW))
json.dump(RES, open(os.path.join(HERE, "fhs1_field.json"), "w")); open(os.path.join(HERE, "fhs1_field.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
