"""Beside N, no vote: the greatest numbers of bunch_one.py sit at its longest wavelength, one e-fold in radius. Longer ones here, as graded and with the mean pull on the matter inside taken off for l = 1 (free fall, as the rule asks; bunch_free.py). python3 -W ignore long_waves.py <canonical|alt>
The bell of 0.35 in ln r stays, so from about two e-folds on a wave is one single bump or dip."""
import math, sys
import numpy as np
import bunch_one as B
f = sys.argv[1]
for name, (lm, fb, rad) in list(B.lumps(f).items())[1:]:
    top = {}
    for r0 in rad:
        q = B.Lump(lm, fb, B.A0[f], r0)
        for L in (1., 1.5, 2.5, 5.):
            for l in (0, 1, 2, 3):
                for ph in (0., math.pi / 2, math.pi / 4):
                    w = q.wave(l, L, ph); v = [('as graded', w)]
                    if l == 1: d = w['d'][:, -1] / q.mu[-1]; y = q.rho * d * q.r**4; k = np.concatenate([[0], np.cumsum(y[1:] + y[:-1]) * q.dx / 2]); v.append(('free fall', dict(w, N=(-4 * math.pi * B.G / 3 * k / q.r**2)[:, None] * q.mu[None])))
                    else: v.append(('free fall', w))
                    for t, x in v:
                        for z in (.05, .2, .5): top[t, L] = max(top.get((t, L), (-9,)), (q.number(x, z, 'whole'), r0, l, z))
    print(f'[{f}] {name}: ' + '; '.join(f'{t}, {L:g} e-folds {v[0]:.3f} (l = {v[2]}, {v[1]:.0f} kpc)' for (t, L), v in sorted(top.items())), flush=True)
