"""HEQ5B step 2, after the words. 1: the lane's stored scenes scored with the gas where the Bullet's is, and drag's share of the lens lag.
2: a companion that holds only a real supply of cold charge. 3: what a loss that grows with density or speed would do."""
import sys, json, math, os
import numpy as np
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..', 'CXC2_bullet_scene'))
import re
src = open(os.path.join(H, '..', 'CXC2_bullet_scene', 'cxc2.py')).read(); ns = {}   # the lane's score, read out alone
exec('KM = ((0.31, 0.085), (0.18, 0.078)); EF = 0.195; UNIT = {"a": 18.27, "b": 31.0}; L5, L3 = 34.6, 16.3; M3 = 11.83; GASAT = (0.209, 0.194)\n' + re.search(r'GASLAG *= *[0-9.]+', src).group(0) + '\n' + src[src.index('def score'):src.index('def line')], ns)
D = os.path.join(H, '..', 'HEQ5_slow_loss', 'cases')
print('1. lane, 2,700 km/s: chi2 as graded / gas at 209 and 194 kpc; lens peak behind galaxy, kpc')
for fin in ('', '_finer'):
    for t in ('0.25', '0.5', '1', '2', '4', '1e+09'):
        s = 'tau %-6s %-6s' % (t, fin[1:])
        for b in (0, 300):
            p = os.path.join(D, f'tau{t}_b{b}_v2700{fin}.json')
            if os.path.exists(p):
                o = json.load(open(p)); a, c = ns['score'](o), ns['score'](o, place=True); s += ' | b %3d: %.1f %s / %.1f (mass %.1f) %s, lag %.0f %.0f, gas peaks %d' % (b, a['c'], a['word'], c['c'], c['mass'], c['word'], *[1000 * x for x in o['maps']['50']['d']], o['npeaks_gas'])
        print(s)
G = 4.49852e-6; Q = 3.15576e16 ** 2 / 3.08568e19; A0 = {'canonical': 9.3603e-11 * Q, 'alt': 1.1312e-10 * Q}
ah = lambda M: (2. if M < 3e9 else 4. if M < 3e10 else 8.) / 2.4142 if M > 3e8 else .5 / 2.4142
def Mc(r, M, a0, D0):
    x = G * M / (r + ah(M)) ** 2 / a0; return a0 * r * r / G * np.maximum(.5 * (np.sqrt(x * x + 4 * x) - x), D0)
def rho(r, *a): return (Mc(r * 1.001, *a) - Mc(r * .999, *a)) / (.002 * r) / (4 * math.pi * r * r)
print('\n2. companion in a galaxy of 6e10 Msun, y0 0.13. T = time for its speed to fall by e, over tau. Full = charge out to the tidal radius (lane); supply = no more than S times its ordinary matter')
for f, a0 in A0.items():
    D0 = .13 / 1.13
    for d in (50., 100., 200.):
        for Ms in (1e6, 1e8, 3e9):
            s = f'  {f} {d:.0f} kpc, companion {Ms:.0e}:'
            for S in (1e30, 60, 20):
                Mt = lambda r, M, top=1e40: M * (r / (r + ah(M))) ** 2 + np.minimum(Mc(r, M, a0, D0), top)
                lo, hi = 1e-3, d
                for _ in range(80):
                    r = math.sqrt(lo * hi)
                    if Mt(r, Ms, S * Ms) / r ** 3 > 2 * Mt(d, 6e10) / d ** 3: lo = r
                    else: hi = r
                rt = lo; re_ = rt
                if Mc(rt, Ms, a0, D0) > S * Ms:
                    lo, hi = 1e-3, rt
                    for _ in range(80):
                        r = math.sqrt(lo * hi)
                        if Mc(r, Ms, a0, D0) < S * Ms: lo = r
                        else: hi = r
                    re_ = lo
                r = np.geomspace(1e-3 * re_, re_, 6000); rs, rh = rho(r, Ms, a0, D0), rho(d, 6e10, a0, D0)
                y = 4 * math.pi * rs * rh / (rs + rh) * r ** 3; F = float(np.sum(.5 * (y[1:] + y[:-1]) * np.diff(np.log(r)))); T = Mt(re_, Ms, S * Ms) / F
                s += ' %s T %.1f (edge %.1f kpc, charge/ordinary %.0f)' % ('full' if S > 1e9 else 'supply %d' % S, T, re_, Mc(re_, Ms, a0, D0) / Ms)
            print(s)
print('\n3. density and speed: the Bullet against galaxies (canonical)')
a0 = A0['canonical']; D0 = .13 / 1.13; v = 5500.; rb = 28.79e14 / 1e9 / math.pi ** 2 * 3
print('   mean cold density of the main halo %.1e Msun/kpc3 (4.54e14 in 0.5 Mpc)' % (4.541e14 / (4 / 3 * math.pi * 500 ** 3)))
rb = 4.541e14 / (4 / 3 * math.pi * 500 ** 3)
for M, R in ((1e9, 9.1), (1e10, 29.9), (1e11, 96.5)):
    m = float(Mc(R, M, a0, D0)); rg = m / (4 / 3 * math.pi * R ** 3); vc = math.sqrt(G * (m + M) / R) / 1.0227
    print('   galaxy %.0e: mean density inside R %.1e, circular speed at R %.0f km/s, time round %.1f Gyr. tau 4 there means in the Bullet: %.2g if the loss goes with density, %.2g with density x speed, %.2g with density / speed^3' % (M, rg, vc, 2 * math.pi * R / vc / 1.0227, 4 * rg / rb, 4 * rg * vc / (rb * v), 4 * rg / vc ** 3 / (rb / v ** 3)))
print('\n4. can the push hold the halos put into the scene? Its flux stays below 1, so cold mass inside r stays below a0 r^2/G. Bodies halo n 1, R 0.5 Mpc: mass inside r over that ceiling')
for f, a0 in A0.items():
    for nm, M in (('main', 4.541e14), ('small', 2.960e14)):
        k = lambda r: (np.sin(np.pi * r / 500) - np.pi * r / 500 * np.cos(np.pi * r / 500)) / np.pi
        print('   ', f, nm, ' '.join('%d kpc %.1f' % (r, M * k(r) * G / (a0 * r * r)) for r in (50, 100, 200, 300, 500)))
