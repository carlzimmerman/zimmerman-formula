"""Check K4: halo-model P_mm over CAMB HMcode-2020 (no feedback, sigma8 0.811) at z 0.3, 0.1 < k < 5 /Mpc.
Also prints R(k) at z 0.3 per footing from the saved files."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2_halomodel as hm

g = np.load(os.path.join(HERE, "r2_camb_grid.npz"))
K, Z, Pn = g["K"], g["Z"], g["Pnofb"]
iz = np.argmin(abs(Z - 0.3))
k = np.geomspace(0.1, 5.0, 12)
R, Pmm_h, Plin, lowfix = hm.R_of_kz(0.3, hm.A0["canonical"], k / hm.H, return_parts=True)
Pmm = Pmm_h / hm.H**3  # (Mpc/h)^3 -> Mpc^3
Phm = np.exp(np.interp(np.log(k), np.log(K), np.log(Pn[iz])))
ratio = Pmm / Phm
print("Z used", Z[iz], "low-mass 2h fix", lowfix)
for a, b in zip(k, ratio):
    print(f"k={a:.3f}/Mpc  P_halomodel/P_HMcode = {b:.3f}")
print("K4 within factor 2:", bool(np.all((ratio > 0.5) & (ratio < 2.0))))
for foot in ["canonical", "alt"]:
    d = np.load(os.path.join(HERE, f"r2_R_{foot}.npz"))
    i3 = np.argmin(abs(d["z"] - 0.3))
    print(foot, "R(z=0.3):", {kk: round(float(np.interp(np.log(kk), np.log(d["k"]), d["R"][i3])), 4) for kk in [0.1, 0.3, 1, 3]})
    for zz in [0.1, 0.5, 1.0, 2.0, 3.0]:
        j = np.argmin(abs(d["z"] - zz))
        print("   z", d["z"][j], "R(k=0.01,0.3,1)", [round(float(np.interp(np.log(kk), np.log(d["k"]), d["R"][j])), 3) for kk in [0.01, 0.3, 1]])
