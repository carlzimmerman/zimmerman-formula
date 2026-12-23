"""GWP11B: the page's section 3, done again by hand (own integrals). python3 -B hand.py -> hand.out"""
from model import *
from scipy.integrate import quad
from scipy.optimize import brentq
out = open('hand.out', 'w'); K2 = 1 / VK ** 2; D0h = .08 / 1.08
def say(x): print(x); out.write(x + '\n')
for f in A0:
    a = A0[f]; yc = .75 * (VSTAR[f] * VK) ** 2; say(f'{f}: v* {VSTAR[f]:.1f} km/s, y_c {yc * K2:.4g} (km/s)^2 = {yc * K2 / 299792.458 ** 2:.2e} c^2')
    def depth(M, rh, z=0., r0=2.):
        ah = rh / (1 + 2 ** .5); d = D0h * H(z) / H0; e = d / (1 - d); yb = lambda r: G * M / (r + ah) ** 2 / a
        law = lambda r: .5 * (yb(r) + np.sqrt(yb(r) ** 2 + 4 * yb(r))); R = brentq(lambda r: law(r) - e, 5, 1e5); return quad(lambda r: a * law(r), r0, R, limit=400)[0], R
    for M, rh in ((.01, 4), (.1, 8), (.3, 11)):
        y, R = depth(M, rh); say(f'   settled {M * 1e12:.0e} Msun: depth at 2 kpc over y_c {y / yc:.2f}, R {R:.0f} kpc')
    for z in (0., .5):
        ycz = yc * (H0 / H(z)) ** 2; m = brentq(lambda m: depth(m, 8 * (m / .1) ** .3, z)[0] - ycz, .01, 3); say(f'   whole halos on the law end at z {z}: {m * 1e12:.2e} Msun')
    for V in (450., 1000., 1300.):
        q = (V * VK) ** 2 / a
        def top(rf, all_, n=20000):                              # isothermal halo; background left out
            r = np.geomspace(max(rf, .1), 5 * q / D0h, n); D = q * (r - (0 if all_ else rf)) / r ** 2; D = np.minimum(D, 1 - 1e-6); e = np.where(D > D0h, np.maximum(.08, D / (1 - D)), 0); return a * np.trapz(e, r)
        s = []
        for al in (0, 1):
            hi = q / D0h * 1.01; s.append('never' if top(.1, al) < yc else f'{brentq(lambda x: top(x, al) - yc, .1, hi):.0f} kpc')
        say(f'   isothermal halo turning at {V:.0f} km/s: free inside {s[0]} (free charge makes no push); {s[1]} if all charge made push')
