"""THK1 post-result check (information): gas V^2 reconstruction at z_g 0.15 vs 0.40 on 12 slow galaxies. Run from the repo root."""
import sys, numpy as np
sys.path.insert(0, "closure_2026_12_07/THK1_disc_thickness_tilt"); import thk1 as T
Q8 = T.Q8; G = Q8.load_sparc()
slow = [i for i, q in enumerate(G) if 0 < q["meta"]["Vflat"] < 100][::4][:12]
for i in slow:
    q = G[i]; g = Q8.grid_for(q, Q8.GRID); dep = Q8.Dep(g); out = []
    for zg in (0.15, 0.40):
        c = T.components(q, g, dep, zg, T.zd_qx8(q))
        y = np.sign(q["Vgas"]) * q["Vgas"] ** 2; m = np.abs(y) > 1
        out.append(float(np.sqrt(np.mean(((c["v2"]["gas"][m] - y[m]) / np.abs(y[m])) ** 2))))
    print(f"{q['name']:12s} Vflat {q['meta']['Vflat']:5.1f} Rd {q['meta']['Rdisk']:.2f}  gas V^2 recon frac rms: zg0.15 {out[0]:.3f}  zg0.40 {out[1]:.3f}")
