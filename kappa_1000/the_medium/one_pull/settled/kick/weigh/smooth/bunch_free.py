"""Beside N, no vote: bunch_one.py weighs its l = 1 waves without taking off the mean pull on the matter inside, though the rule asks for it. The matter outside r pulls the inside of an l = 1 wave evenly: that part of the potential drops out in free fall. Here it is left out. python3 -W ignore bunch_free.py"""
import math
import numpy as np
import bunch_one as B
for f in B.A0:
    for name, (lm, fb, rad) in B.lumps(f).items():
        top = {True: (-9,), False: (-9,)}
        for r0 in rad:
            q = B.Lump(lm, fb, B.A0[f], r0)
            for L in B.WL:
                for ph in (0., math.pi / 2):
                    w = q.wave(1, L, ph); fr = dict(w); d = w['d'][:, -1] / q.mu[-1]; r = q.r; k = np.concatenate([[0], np.cumsum((q.rho * d * r**4)[1:] + (q.rho * d * r**4)[:-1]) * q.dx / 2]); fr['N'] = (-4 * math.pi * B.G / 3 * k / r**2)[:, None] * q.mu[None]
                    for z in B.SZ:
                        for free, y in ((False, w), (True, fr)): top[free] = max(top[free], (q.number(y, z, 'whole'), r0, L, z))
        print(f'[{f}] {name}, l = 1: as graded {top[False][0]:.3g}, in free fall {top[True][0]:.3g} at {top[True][1]:.0f} kpc', flush=True)
