"""SSG1, recorded item (not gated): the lone Sun under the adopted blend, spherical Newton solver of ssg1_sph.py at four
grid densities, to see whether a grid-converged number exists with this method. Also prints min Y and min Z/Z_b.
Criteria FROZEN_CRITERIA.md (b257d549f9). kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
Usage: nice -n 10 python3 -I -B ssg1_sph_blend_probe.py > ssg1_sph_blend_probe.out"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "ssg1_sph.py")).read().split("FAR = np.array")[0])
FARP = np.array([30, 100, 300, 1000.0])
print("SSG1 lone Sun under the blend: grid study (recorded, not gated)")
for foot, (a0, Lpc) in FOOT.items():
    for npd in (500, 1000, 2000, 4000):
        S = Sph(MSUN, R_SUN, a0, Lpc, 1e5, npd, "blend"); S.solve(maxit=600)
        gN = S.ystar / FARP ** 2
        rat = (gN + np.interp(FARP, S.s, S.Y)) / (gN + lawS_y(gN))
        print(f"{foot} npd {npd} nodes {S.s.size}: Newton err {S.err:.1e} (iters {S.iters}); g/g_lawS at {FARP.tolist()} L* "
              + " ".join(f"{v:.4f}" for v in rat) + f"; min Y {S.Y[1:].min():.2e}; min Z/Z_b {S.Zm.min() / S.Zb:.1f}", flush=True)
