"""CXC4 blind, known answers (a) push of a resting halo on the mesh against the round solution, (b) a halo alone keeps its lens mass."""
import numpy as np, json, sys
from scene import *
out = open(H + "/checks.txt", "a")
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
for ft, th, mu in ([("canonical", .5, m) for m in (3.5, 5, 6.3, 8)] + [("alt", .5, 3.5), ("alt", .5, 5)] if len(sys.argv) < 2 else [(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]))]):
    for i in (0, 1):
        j = dict(ft=ft, th=th, mode="soft", mg=1.5, gas=.17, lens=1., res=1., dx=.032, alpha=1., mu=mu); P, h = settled(j, i)
        key = "_".join(str(j[k]) for k in ("mode", "ft", "th", "mu", "mg", "gas", "lens", "res", "dx")) + f"_{i}"; _, g, _, o, e = read(f"{X}/rest_{key}.out"); n = round((len(e)/4)**(1/3)); e = e.reshape(4, n, n, n); c = (np.arange(n) - .5)*.032 - (n - 2)*.016
        x, y, z = np.meshgrid(c, c, c, indexing="ij"); r = np.sqrt(x**2 + y**2 + z**2); rad = (e[0]*x + e[1]*y + e[2]*z)/r; q = []
        for a in np.arange(.1, h["R"], .04):
            k = (r > a) & (r < min(a + .04, h["R"])); k[[0, -1]] = 0; q.append(float(rad[k].mean()/np.interp(r[k], h["rg"], h["g"]).mean()) - 1) if k.sum() else None
        o2 = []
        for a in np.arange(h["R"], h["R"] + .3, .05): k = (r > a) & (r < a + .05); o2.append(float(rad[k].mean()/ (A0[ft]*np.interp(r[k], h["ro"], h["uo"]).mean())) - 1)
        fn = f"{X}/alone_{key}"; mg = .015; write(fn + ".in", [[0, 0, 0]], [[0, 0, 0]], mg, [tuple(p) for p in P], .03); sim(fn + ".in", fn + ".out", 0, mu, th, A0[ft], G0, (80, 80, 80), .032, 0, .40, fn + ".log", 1., 2)
        m = [float(l.split("M300")[1].split()[0]) for l in open(fn + ".log") if "of start" in l]
        say(f"{ft} theta {th} mu {mu} halo {i}: R {h['R']:.3f} cold {h['Mc']:.3f} gas {h['Mg']:.3f} lens {h['M300']:.3f}; push mesh/round - 1 inside, every 40 kpc from 100: {' '.join('%+.3f' % v for v in q if v is not None)}; outside, every 50 kpc: {' '.join('%+.3f' % v for v in o2)}; alone 0.39 Gyr: lens mass / start {min(m):.3f} to {max(m):.3f}")
