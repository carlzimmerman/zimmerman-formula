#!/usr/bin/env python3
"""NLW1 post-result information (written after nlw1.out; moves no word): control K1a missed (zero of Zc at z = 0.1031,
not 0.0880, on the paper's Eq. 50 densities). Which Om_m gives 0.0880, and how big is Zc today there and on Eq. 50?
Also: the |Delta(y = 0.1)| <= 0.1 dex window in z around the zero (E2, largest root), per footing.
kappa = 1/2 FITTED. Adopts nothing.
"""
import os, sys, math, json
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import nlw1 as N  # noqa: E402

out = []
def P(s):
    print(s, flush=True); out.append(s)
R = {}
om_088 = brentq(lambda om: brentq(lambda z: N.I_of_z(z, om, 9.1e-5), 0.005, 0.5, xtol=1e-12) - 0.0880, 0.28, 0.34, xtol=1e-8)
R["om_m_for_0880"] = om_088
P(f"Om_m that puts the zero of Zc at z = 0.0880 (Om_r 9.1e-5): {om_088:.4f}")
for foot, a0 in N.FOOT.items():
    z_pap = brentq(lambda z: N.I_of_z(z, 0.3, 1e-4), 0.01, 0.3)
    zc_pap = N.Zc_of_z(0.0, a0, 67.4, 0.3, 1e-4); zc_088 = N.Zc_of_z(0.0, a0, 67.4, om_088, 9.1e-5)
    P(f"[{foot}] Zc(z = 0): Eq. 50 densities (zero at {z_pap:.4f}) {zc_pap:.3f}; Om_m {om_088:.4f} (zero at 0.0880) {zc_088:.3f}; adopted Om_m 0.315 {N.Zc_of_z(0.0, a0):.3f}")
    z0 = brentq(lambda z: N.I_of_z(z), 0.01, 0.3, xtol=1e-12)
    zz = np.linspace(0.0, 0.2, 2001); ok = []
    for z in zz:
        mu = N.mu_eff(N.fp_e2, N.Zc_of_z(z, a0)); rt = N.roots(mu, 0.1)
        ok.append(abs(math.log10(rt[-1] / 0.1 / N.nu_law(0.1))) <= 0.1)
    ok = np.array(ok); inside = zz[ok]
    P(f"[{foot}] |Delta(y = 0.1)| <= 0.1 dex (E2, largest root) for z in [{inside.min():.4f}, {inside.max():.4f}] around the zero {z0:.4f}; "
      f"well-posed (D1) only at the zero itself")
    R[foot] = dict(Zc0_eq50=zc_pap, Zc0_om0880=zc_088, window=[float(inside.min()), float(inside.max())], z0=z0)
with open(os.path.join(HERE, "nlw1_k1info.json"), "w") as fh: json.dump(R, fh, indent=1)
with open(os.path.join(HERE, "nlw1_k1info.out"), "w") as fh: fh.write("\n".join(out) + "\n")
