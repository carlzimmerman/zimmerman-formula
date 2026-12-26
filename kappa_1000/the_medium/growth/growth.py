"""R1 (growth), R2, R3, R5, R6 of LINE_FIRST.md: linear growth of matter with a law carried by a clock of stiffness f(K). python3 growth.py; about a minute."""
import math, sys, pathlib, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = pathlib.Path(__file__).resolve().parents[3]; sys.path.insert(0, str(ROOT / 'campaign_fresh_gravity'))
import CFG4_common as C4
C, KPC, MPC, G_ = 299792458., C4.KPC, C4.MPC, C4.G_SI
OM, h = .315, .674; H0 = h * 1e5 / MPC; RHO0 = 3 * H0**2 / (8 * math.pi * G_); trap = getattr(np, 'trapezoid', None) or np.trapz
E = lambda a: np.sqrt(OM * a**-3. + 1 - OM); X = lambda u: (-u + np.sqrt(u * u + 4 * u)) / 2
W_T = lambda u: X(u) / u; W_L = lambda u: (-1 + (u + 2) / np.sqrt(u * u + 4 * u)) / 2          # the law's extra slope across and along the pull
kv = np.geomspace(1e-5, 1e2, 4000); q = kv / (OM * h * h); T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q)**2 + (5.46 * q)**3 + (6.71 * q)**4)**-.25; P = kv**.965 * T**2; x = kv * 8 / h
P *= .81**2 / trap(P * (3 * (np.sin(x) - x * np.cos(x)) / x**3)**2 * kv**2 / (2 * math.pi**2), kv); GWEB = 1.5 * H0**2 * OM * math.sqrt(trap(P / (2 * math.pi**2), kv)) * MPC   # usual pull of the web today
AG = np.geomspace(1e-4, 1, 600)
def d_std(a): u = np.linspace(1e-7, a, 3000); return 2.5 * OM * E(a) * trap((u * E(u))**-3., u)
DG = np.array([d_std(a) for a in AG]); DG /= DG[-1]
SOFT = {'root': lambda K, K1: (1 + (K / K1)**2)**-1.5, 'law': lambda K, K1: (1 + np.abs(K) / K1)**-2., 'none': lambda K, K1: 1 + 0 * K}       # f''/(2 lam0)
def grow(k, lam0, K1, form, a0, zs=(2., 0.), web=1.):
    """matter clumping over the standard one at redshifts zs; K1 in units of H0"""
    k2 = (k * MPC**-1 * C / H0)**2; base = lambda a: np.interp(a, AG, DG); ai = 1 / 300.
    def f(N, y):
        a = math.exp(N); H = float(E(a)); d, dv, p, Q = y; D = float(base(a)); up = max(abs(d) / (D / float(base(ai))), 1.); u = web * GWEB * D / a**2 * up / a0; W = (2 * W_T(u) + W_L(u)) / 3; al = 2 * W / (1 + W)
        Ph = Q / (2 * a) - 1.5 * OM * d / (a * k2); return [dv / H, (-2 * H * dv - k2 * Ph / a**2) / H, (Q / (a * al) - Ph) / H, -lam0 * SOFT[form](3 * H, K1) * k2 * p / a / H]
    a = ai; y0 = [1., float(E(a)), 0., 0.]; y0[2] = 1.5 * OM / (a * k2) / (1.5 * float(E(a)))          # clock falls with matter
    out = []
    for l in (lam0, 0.):
        L0, lam0 = lam0, l; s = solve_ivp(f, (math.log(ai), 0), y0, method='LSODA', rtol=1e-7, atol=1e-12, dense_output=True); out.append([abs(float(s.sol(-math.log(1 + z))[0])) for z in zs]); lam0 = L0
    return np.array(out[0]) / np.array(out[1])
def biggest(job):
    """greatest lam0 allowed by growth (R2) and by gas (R3)"""
    K1, form, a0, web = job
    r2 = lambda L: max(max(grow(k, 10**L, K1, form, a0, web=web)) for k in (.05, .2)) - 1.02; r3 = lambda L: max(grow(3., 10**L, K1, form, a0, (2.2, 3., 4.2), web=web)) - 1.05
    def root(F):
        L = -8.
        while L < 1 and F(L) < 0: L += 1.
        return 10**brentq(F, L - 1, L, xtol=.01) if L > -8 and F(L) > 0 else (np.inf if L >= 1 else 1e-8)
    return root(r2), root(r3)
def change(u, v, lam):   # worst ripple, as in ../weight
    y = u + X(u); s = np.linspace(0, 1, 91)[None] ** 2; y = np.atleast_1d(y)[:, None]; al = 2 * (1 + y * s) / (1 + y)**2; b = al * (v / C)**2 / np.atleast_1d(lam)[:, None]; d = 1 - b / (1 - al / 2); return np.where(d > 0, np.abs((1 - b) / np.where(d > 0, d, 1) - 1), np.inf).max(1)
def places(a0):
    c = lambda k: np.concatenate([g[k] for g in C4.load_sparc()]); r = c('R') * KPC; g = (np.sign(c('Vgas')) * c('Vgas')**2 + .6 * c('Vdisk')**2 + .84 * c('Vbul')**2) * 1e6 / r; g = g[(g > 0)] / a0; return np.append(np.quantile(g, np.linspace(.005, 1, 300)), 5e-4)
def stiff(lam0, K1, u, v, a0, form):   # what is left of lam0 where the motion asks for f' = 4 v X/c^2
    t = 4 * v * a0 * X(u) / C**2 / (2 * lam0 * K1 * H0); return lam0 * np.where(t < 1, (1 - np.minimum(t, 1)**2)**1.5 if form == 'root' else (1 - np.minimum(t, 1))**2, 1e-30)
def smallest(K1, v, a0, form, U):
    ok = lambda L: change(U, v, stiff(10**L, K1, U, v, a0, form)).max() <= .1; lo, hi = -8., 2.
    for _ in range(40): m = (lo + hi) / 2; lo, hi = (lo, m) if ok(m) else (m, hi)
    return 10**hi
if __name__ == '__main__':
    print(f'usual pull of the web today {GWEB:.2e} m/s^2\n\nR1. KNOWN ANSWERS, constant lam (SHO30: 5.4e-6; growth 4.36, 5.77 canonical and 4.85, 6.51 alt at lam 4e-3, 0.04, k 0.05, z 2)')
    for f in C4.FOOTS:
        a0 = C4.A0[f]; m = 10**brentq(lambda L: grow(.05, 10**L, 1, 'none', a0)[0] - 1.02, -7, -4, xtol=.005); print(f'   {f:9s}: greatest lam for 2 per cent at z = 2 {m:.1e}; growth ' + ', '.join(f'{grow(.05, l, 1, "none", a0)[0]:.2f} at {l:g}' for l in (4e-3, 4e-2)) + '; k = 0.2: ' + ', '.join('%.2f/%.2f at %g' % (*grow(.2, l, 1, 'none', a0), l) for l in (1e-6, 1e-5, 1e-4)))
    KS = (.01, .03, .05, .1, .15, .2, .25, .3, .35, .5, 1., 1e4)
    with ProcessPoolExecutor(6) as ex:
        for form, name in (('root', 'THE CANDIDATE (root cap)'), ('law', "beside it: cap of the law's own shape")):
            print(f'\nR2, R3, R5. {name}: lam0 between the motion of galaxies and growth')
            for f in C4.FOOTS:
                a0 = C4.A0[f]; U = places(a0); B = list(ex.map(biggest, [(K, form, a0, 1.) for K in KS])); print(f'   {f}')
                for K, (g2, g3) in zip(KS, B): lo, lo6 = smallest(K, 370e3, a0, form, U), smallest(K, 620e3, a0, form, U); top = min(g2, g3, .01); print(f'      K1 = {K:<6g} H0: growth allows {g2:.1e}, gas {g3:.1e}; motion at 370 km/s asks {lo:.1e} (620: {lo6:.1e}); room {top/lo:.3g}' + (' OPEN' if top > lo else ' shut'))
        print('\nweb pull three times weaker / stronger, root cap, K1 = 0.1:', '; '.join(f'{f} ' + ' / '.join(f'{min(b):.1e}' for b in ex.map(biggest, [(.1, 'root', C4.A0[f], w) for w in (1/3, 3.)])) for f in C4.FOOTS))
    print('\nR6. on the web lam_eff > 0 always, so (w/ck)^2 = lam_eff (2 - alpha)/(2 alpha) > 0; expansion: the term adds at most ' + ', '.join(f'{2 * l * K * K / 6:.0e} (lam0 {l:g}, K1 {K:g})' for l, K in ((1e-3, .1), (1e-2, .3))) + ' of today\'s energy; only the trace K enters, so gravity waves run at the speed of light')
