"""E6 of LINE_SECOND.md: a galaxy moving at 370 or 620 km/s through the resting clock; the rule of ../growth/growth.py (checked twice in ../weight), with constant stiffness lam since s = 1 there, and the cold pull counted, so the pull is the law's. python3 motion.py"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'growth'))
import numpy as np, growth as g
for f in g.C4.FOOTS:
    a0 = g.C4.A0[f]; U = g.places(a0)
    for lam, mu2 in ((10, .1), (1, .01), (100, 1.), (2.5, .1)):
        K1 = np.sqrt(mu2 / lam); print(f'{f}, lam {lam:g}, mu^2 {mu2:g}: ' + '; '.join(f'at {v:.0f} km/s the pull changes by at most {g.change(U, v * 1e3, np.full(len(U), lam)).max():.1e}, stretching it asks for over K1 {(2 * v * 1e3 * a0 * U_X / (g.C**2 * lam * K1 * g.H0)).max():.1e}' for v in (370, 620) for U_X in (g.X(U),)))
    print(f'{f}, sabotage b, always at rest with lam 10: growth of matter by z = 2 and today over the usual, k = 0.05: ' + ' and '.join(f'{x:.2f}' for x in g.grow(.05, 10, 1, "none", a0)) + ' with the cold pull still counted in full (it would not be: then only ordinary matter pulls)')
