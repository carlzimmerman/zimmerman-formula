"""Beside N, no vote: does the number of bunch_one.py keep growing for bumps wider than its bell of 0.35 in ln r? python3 -W ignore wide_waves.py <canonical|alt> <lump>
One bump (no wave in it), bells of 0.35, 0.5 and 0.7, on a wider stretch of radii; the rule in free fall (l = 1 without the mean pull on the matter inside), the old reading beside it as control."""
import math, pathlib, sys, types
import numpy as np
H = pathlib.Path(__file__).resolve().parent; t = (H / 'bunch_one.py').read_text()
for a, b in (('2 * .35**2', '2 * BELL[0]**2'), ('np.abs(s.x - math.log(s.r0)) < 1.2', 'np.abs(s.x - math.log(s.r0)) < 1.9')): assert t.count(a) == 1; t = t.replace(a, b)
B = types.ModuleType('b'); B.__file__ = str(H / 'bunch_one.py'); B.BELL = [.35]; exec(compile(t, 'bunch_one.py', 'exec'), B.__dict__)
f, name = sys.argv[1], sys.argv[2].replace('_', ' '); lm, fb, rad = B.lumps(f)[name]; o = []
for bell in (.35, .5, .7):
    B.BELL[0] = bell; top = {'whole': (-9,), 'old': (-9,)}
    for r0 in [r for r in rad if 25 < r < 300]:
        q = B.Lump(lm, fb, B.A0[f], r0, wide=2.1)
        for l in (0, 1, 2):
            w = q.wave(l, 1e6, 0.)
            for how in top:
                x = w
                if l == 1 and how == 'whole': d = w['d'][:, -1] / q.mu[-1]; y = q.rho * d * q.r**4; k = np.concatenate([[0], np.cumsum(y[1:] + y[:-1]) * q.dx / 2]); x = dict(w, N=(-4 * math.pi * B.G / 3 * k / q.r**2)[:, None] * q.mu[None])
                for z in (.05, .2): top[how] = max(top[how], (q.number(x, z, how), r0, l))
    o.append(f'bell {bell:g}: rule {top["whole"][0]:.3f} (l = {top["whole"][2]}, {top["whole"][1]:.0f} kpc), old {top["old"][0]:.2f}')
print(f'[{f}] {name}: ' + '; '.join(o))
