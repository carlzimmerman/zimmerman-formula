"""Control C4 (must PASS): the r_e arithmetic and FXG2's K3 identity.
Exit 0 = reproduced (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import g8shape_common as C
G, MSUN, AU = C.G, C.MSUN, C.AU
bad = 0
for foot in C.FOOT:
    re1 = math.sqrt(G * 1.5 * MSUN / 1.9e-10) / AU / 1e3
    re2 = math.sqrt(G * 1.5 * MSUN / 1.778e-10) / AU / 1e3
    ok = abs(re1 - 6.84313) <= 5e-4 and abs(re2 - 7.07401) <= 5e-4
    bad += (not ok)
    print("  %-9s r_e(1.5, 1.9e-10) %.5f kAU (6.84313); r_e(1.5, 1.778e-10) %.5f kAU (7.07401) %s"
          % (foot, re1, re2, "PASS" if ok else "FAIL"))
B = C.M.harness("bins")
k3 = 0.0
for foot in C.FOOT:
    a0 = C.A0[foot]
    r = B.pop["r3d"]; Mt = B.pop["Mt"]
    for sh in ("step", "gk", "din"):
        f_rm = dict(key="B", shape=sh, L=math.sqrt(G * MSUN / a0), gamma=0.5)
        ctx = dict(r=r, M=Mt, T=B.TAU0, g=np.sqrt((G * Mt * MSUN / r ** 2) ** 2 + a0 ** 2), rho=0.0 * r)
        s_rm = C.M.S_branch([f_rm], dict(ctx, ge=a0), a0)
        s_re = C.h_shape(sh, r / np.sqrt(G * Mt * MSUN / a0), f_rm)
        k3 = max(k3, float(np.max(np.abs(s_rm - s_re))))
ok3 = k3 < 1e-12
bad += (not ok3)
print("  K3 identity (RE with g_ext := a0 == RM) max |dS| %.2e over %d pairs %s"
      % (k3, B.pop["r3d"].size, "PASS" if ok3 else "FAIL"))
print("C4 %s" % ("PASS" if bad == 0 else "FAIL"))
sys.exit(0 if bad == 0 else 1)
