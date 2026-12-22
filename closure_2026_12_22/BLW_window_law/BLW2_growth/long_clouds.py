#!/usr/bin/env python3
"""BLW2 part 4b: extra over ordinary pull in long (filament) and round clouds on the mesh; mean pull over the cloud (virial average), mean matter outside. -> long_clouds.out"""
from mesh import *
from growth_lin import *
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
n = 96; ax = (np.arange(n) - n / 2 + .5)
P("BLW2 long clouds: extra over ordinary (cold included) pull, virial average over an even cloud of contrast Delta; radius 9 cells of 96")
for f, a0 in FOOT.items():
    for z in (2, 3, 5):
        for r in (.1, .3):
            a = 1 / (1 + z); rc = r / a; box = rc / 9 * n; M = Mesh(n, box, .15); L = {"round": [], "long": []}
            sub = (np.arange(4) + .5) / 4 - .5
            for nm, dim in (("round", 3), ("long", 2)):
                c = np.zeros((n,) * 3, np.float32); x = [ax.reshape([-1 if i == d else 1 for i in range(3)]) for d in range(3)]
                for u in sub:
                    for v in sub:
                        for w in (sub if dim == 3 else (0,)): c += ((x[0] + u) ** 2 + (x[1] + v) ** 2 + ((x[2] + w) ** 2 if dim == 3 else 0) < 81)
                c /= 4 ** dim
                for De in (2.5, 4, 7, 12, 30):
                    k = M.fft((1 + (De - 1) * c).astype(np.float32)); pn = M.newton(k, a); row = []
                    vir = lambda ph: sum(float((c * M.grad(ph, d) * x[d]).sum()) for d in range(dim)); o = vir(pn)
                    for D in (2, DTA, 10, 20): row.append(vir(M.extra(k, a, a0, D)[0]) / o)
                    L[nm].append(row)
            for nm in L: P(f"[{f}] z {z} r {r} Mpc {nm:5s}, contrast 2.5 4 7 12 30 | " + " | ".join(f"D {D:.3g}: " + " ".join(f"{q[i]:.2f}" for q in L[nm]) for i, D in enumerate((2, DTA, 10, 20))))
open(os.path.join(HERE, "long_clouds.out"), "w").write("\n".join(OUT) + "\n")
