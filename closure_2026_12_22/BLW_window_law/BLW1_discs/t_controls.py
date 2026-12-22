#!/usr/bin/env python3
"""BLW1 control P and first look at an exponential disc: point mass, Plummer sphere, thick exponential disc.  --mutate: deep constant 3/4 -> 1/2."""
import sys, time
from blwlib import *
MUT = "--mutate" in sys.argv; bad = 0; M = 1e10
for sh in W.SHAPES:
    t = time.time(); pt = Comp(1, 0, 0, lambda r: np.full_like(r, M / (4 * math.pi / 3 * 1e-9)), 1e-6, 1e-3, 200); b = 2.; pl = Comp(1, 0, 0, lambda r: 3 * M / (4 * math.pi * b ** 3) * (1 + (r / b) ** 2) ** -2.5, 1e-3, 400.)
    for nm, c, tol in (("point", pt, .002), ("Plummer b 2", pl, None)):
        F = Field([c], sh, .5, .3, 2e5, mut=MUT)
        for r0 in (.5, 2., 6., 20., 60.):
            o = F.pull(r0, 0., [[1.]]); Mi = c.m[c.r < r0].sum() if nm == "point" else M * r0 ** 3 / (r0 * r0 + b * b) ** 1.5; gN = G * Mi / r0 ** 2; d = [math.log10((gN - o[0, 1 + f, 0]) / (nu(gN / math.exp(F.a0[f])) * gN)) for f in range(2)]; k = tol and max(map(abs, d)) > tol; bad += bool(k)
            print(f"{sh:8s}{nm:12s} r {r0:5.1f}  Newton windows/direct {-o[0, 0, 0] / gN:.4f}   log10(g/law) canonical {d[0]:+.4f} alt {d[1]:+.4f}{'  FAIL' if k else ''}", flush=True)
        F.close()
    Rd = 3.; dd = Comp(0, 0, .3, lambda r: M / (2 * math.pi * Rd ** 2) * np.exp(-r / Rd), .003, 45.); F = Field([dd], sh, 1., .3, 2e5, mut=MUT)
    for r0 in (1., 3., 6., 12., 25.):
        gN = newton_annulus(r0, dd.dens, .003, 45., .3, 0); o = F.pull(r0, 0., [[1.]]); print(f"{sh:8s}{'exp disc 3':12s} r {r0:5.1f}  Newton windows/direct {-o[0, 0, 0] / gN:.4f}   log10(g/law) canonical {math.log10((gN - o[0, 1, 0]) / (nu(gN / math.exp(F.a0[0])) * gN)):+.4f} alt {math.log10((gN - o[0, 2, 0]) / (nu(gN / math.exp(F.a0[1])) * gN)):+.4f}")
    F.close(); print(f"   [{time.time() - t:.0f} s]", flush=True)
print("CONTROL P", "FAILS" if bad else "PASSES"); sys.exit(1 if bad else 0)
