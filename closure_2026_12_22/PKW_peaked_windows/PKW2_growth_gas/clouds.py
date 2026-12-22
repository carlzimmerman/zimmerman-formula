#!/usr/bin/env python3
"""PKW2 part 3: extra over ordinary pull (cold included) of even bodies of contrast 1 to 30 in both fluids, mean matter outside: round, thread, sheet. -> clouds.out"""
from mesh import *
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
CON = (1, 3, 10, 30); GEO = (("round", 3, 128, 9), ("thread", 2, 320, 16), ("sheet", 1, 1536, 48)); LW = ("m3", "m4", "m3J1", "m3J2")
P("PKW2 clouds: extra over ordinary pull, at the surface (in brackets: averaged over the body, weight distance), contrast " + ", ".join(map(str, CON)) + ". J1, J2: information")
for f, a0 in FOOT.items():
    for z in (2, 3, 5):
        for r in (.05, .1, .3):
            for nm, d, n, rc in GEO:
                a = 1 / (1 + z); M = Mesh(n, r / a / rc * n, .15, d); ax = np.arange(n) - n / 2; x = [ax.reshape([-1 if i == j else 1 for i in range(d)]) for j in range(d)]; c = np.zeros((n,) * d, np.float32); sub = (np.arange(4) + .5) / 4 - .5
                for off in np.stack(np.meshgrid(*[sub] * d), -1).reshape(-1, d): c += sum((x[j] + off[j]) ** 2 for j in range(d)) < rc * rc
                c /= 4 ** d; R = np.sqrt(sum(x[j] ** 2 for j in range(d)) + 0.); sf_ = np.abs(R - rc) < .5; T = {l: [] for l in LW}
                for De in CON:
                    k = M.fft(1 + De * c); g = lambda ph: sum(M.grad(ph, j) * x[j] for j in range(d)); gn = g(M.newton(k, a)); s0, v0 = (gn * sf_).sum(), (gn * c).sum()
                    for l in LW: gx = g(M.extra(k, a, a0, l, k)[0]); T[l].append(((gx * sf_).sum() / s0, (gx * c).sum() / v0))
                P(f"[{f:9s}] z {z} r {r:<4} Mpc {nm:6s} | " + " | ".join(f"{l}: " + " ".join(f"{q[0]:.2f}" for q in T[l]) + " (" + " ".join(f"{q[1]:.2f}" for q in T[l]) + ")" for l in LW))
open(os.path.join(HERE, "clouds.out"), "w").write("\n".join(OUT) + "\n")
