"""VKZ2 stage 2 control C2: (a) Newton-mode K_z of a thin Kuzmin disc vs analytic; (b) AQUAL ladder 480x96 vs 720x144 (D4)."""
import sys, os, math, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vkz2s2_kz as K
A = K.A; Q8 = K.Q8
a, M = 2.0, 1e10; z0 = 0.02 * a
g = A.Grid(0.002 * a, 3000 * a, 480, 96, p=2.0); dep = Q8.Dep(g)
def rho(R, z):
    S = M * a / (2 * math.pi * (R * R + a * a) ** 1.5)
    return S / (2 * z0 * np.cosh(np.clip(z / z0, -50, 50)) ** 2)
Mc = dep(rho)
Phi, _, _ = A.solve(g, Mc, 1.0, mu_one=True)
kz = K.kz_interp(g, Phi)
worst = 0.0
for R in np.linspace(0.5 * a, 10 * a, 12):
    for z in np.linspace(0.1 * a, 0.5 * a, 5):
        an = K.G * M * (a + z) / (R * R + (a + z) ** 2) ** 1.5
        worst = max(worst, abs(kz(R, z) / an - 1))
q = K.galaxy("UGC08550"); hf = lambda R: 0.3 + 0 * R
F1 = K.fields(q, hf, (480, 96), ("canonical",)); F2 = K.fields(q, hf, (720, 144), ("canonical",))
lad = max(abs(K.h_pred(F1["canonical"], R, 8.0) / K.h_pred(F2["canonical"], R, 8.0) - 1) for R in (0.5, 1.5, 3.0, 5.0, 6.5))
out = dict(C2a_kuzmin_max_rel=float(worst), C2a_pass=bool(worst <= 0.03), C2b_ladder_max_rel=float(lad), C2b_pass=bool(lad <= 0.03))
print(json.dumps(out)); json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vkz2s2_c2.json"), "w"), indent=1)
