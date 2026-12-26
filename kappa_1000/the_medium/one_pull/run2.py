"""E1 to E6 of LINE_SECOND.md: runs two.c. python3 run2.py vote|beside|steps|more|rest|spread ; under a minute each when the machine is free."""
import math, subprocess, sys, tempfile, pathlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}; HERE = pathlib.Path(__file__).resolve().parent; G, H0, OM = 4.49850e-6, .674 * .1022712, .315; OL = 1 - OM; RHO = 3 * H0**2 * OM / (8 * math.pi * G)
EXE = str(pathlib.Path(tempfile.mkdtemp()) / 'two'); subprocess.run(['cc', '-O2', '-o', EXE, str(HERE / 'two.c'), '-lm'], check=True)
tof = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5)
def bare(M, share, zc, tilt):
    """when the same patch turns round with no law, one shell at a time"""
    Mg = M * (1 + share); a = 1 / 31.; H = H0 * math.sqrt(OM / a**3 + OL); out = []
    for x in (.1, .5, 1.):
        p = 1.686 * (1 + zc) / 31. * math.sqrt(2) / math.sqrt(x**tilt + x * x); r = (3 * x * Mg / (4 * math.pi * RHO / a**3 * (1 + p)))**(1 / 3); e = lambda t, y: y[1]; e.terminal = True; e.direction = -1
        s = solve_ivp(lambda t, y: [y[1], -G * x * Mg / y[0]**2 + OL * H0**2 * y[0]], (tof(30.), tof(0.)), [r, H * r * (1 - p / 3)], events=e, rtol=1e-8, atol=1e-8); out.append(float(s.t_events[0][0]) if len(s.t_events[0]) else math.inf)
    return out
def go(j):
    f, *rest = j; o = subprocess.run([EXE, repr(A0[f]), *map(str, rest)], capture_output=True, text=True).stdout.split('\n'); d = {'Z': {}, 'P': {}, 'END': None, 'MEAN': None}
    for l in o:
        w = l.split()
        if not w: continue
        if w[0] == 'Z': d['Z'][float(w[1])] = [float(x) for x in w[2:]]
        elif w[0] == 'P': d['P'][float(w[1])] = [[float(x) for x in y.split(':')] for y in w[2:]]
        elif w[0] == 'END': d['END'] = (float(w[1]), ' '.join(w[2:]))
        else: d[w[0]] = [float(x) for x in w[1:]]
    return j, d
def show(o, prof=False):
    (f, M, s, lam, mu2, form, zc, nb, nd, nc, h, tilt, lim, *sp), d = o; b = bare(M, s, zc, tilt)
    print(f'{f}, {M:.0e} Msun ordinary, cold {s:g} times that, lam {lam:g}, mu^2 {mu2:g} H0^2, {dict(two="two phases", stiff="COLD PULL NOT COUNTED", on="ALWAYS AT REST")[form]}, together near z = {zc:g}{"" if not sp else f", s SPREADS at {sp[0]:g} km/s" if sp[0] else f", THE EDGE EATS OUTWARD at {sp[1]:g} km/s"} [{nb}+{nd}+{nc} shells, {d["STEPS"][0]:.0f} steps, {d["STEPS"][1]:.0f} retried, {d["STEPS"][2]:.0f} s]')
    print('      turns round (tenth, half, whole): ' + ', '.join(f'{x:.2f}' for x in d['TA']) + ' Gyr; with no law ' + ', '.join(f'{x:.2f}' for x in b) + (f'; ENDS at {d["END"][0]:.2f} Gyr: {d["END"][1]}' if d['END'] else '; no crossing, runs to today'))
    for z in (3., 2., 1., .5, .2, 0.):
        if z in d['Z']: w = d['Z'][z]; print(f'      z = {z:<4g} whole pull over the law\'s on ordinary matter at 30, 100, 300, 1000 kpc: ' + ' '.join(f'{x:6.3f}' for x in w[:4]) + '   cold over ordinary inside: ' + ' '.join(f'{x:6.2f}' for x in w[4:8]) + f'   speed at 100 kpc {w[9]:.0f} km/s   at rest out to {w[10]:.0f} kpc')
    if d['MEAN']: m = d['MEAN']; print('      average from z = 0.5 on: ' + ', '.join(f'{m[2 * i]:.3f} +- {m[2 * i + 1]:.3f}' for i in range(4)))
    w = d['HOT']; print(f'      the phase: (4/c^2) A g_c is at most {w[0]:.4f} of mu^2 from z = 0.5 on (at {w[2]:.3g} kpc); fell back out of rest {w[3]:.0f} times; greatest s where space is under 3 times the mean density {w[4]:.4f}')
    if prof and 0. in d['P']: print('      today, radius: pull over the law\'s / over Newton\'s with all the matter / cold over ordinary inside: ' + '; '.join(f'{p[0]:.0f}: {p[1]:.2f} / {p[2]:.2f} / {p[3]:.2f}' for p in d['P'][0.]))
    sys.stdout.flush()
N = (120, 500, 140, .004); T = (.3, 45); PATCH = ((1e11, 5.41, 2.), (1e10, 5.41, 2.), (1e11, 29., 2.), (1e12, 5.41, 1.5)); V = (10, .1)
if __name__ == '__main__':
    w = sys.argv[1]
    J = {'vote': [(f, M, s, *V, 'two', z, *N, *T) for M, s, z in PATCH for f in A0],
         'beside': [(f, M, s, l, m, 'two', z, *N, *T) for l, m in ((1, .01), (100, 1.), (2.5, .1)) for M, s, z in PATCH[:1] + PATCH[2:3] for f in A0],
         'steps': [('canonical', 1e11, 5.41, *V, 'two', 2., *n, *T) for n in ((120, 500, 140, .002), (120, 500, 280, .004), (120, 2000, 140, .004), (240, 500, 140, .004))] + [('canonical', 1e11, 5.41, *V, 'two', z, *N, *T) for z in (1., 4.)],
         'more': [('canonical', M, 5.41, *V, 'two', z, *N, *T) for M, z in ((1e8, 3.), (1e9, 2.5), (1e13, .8), (1.56e14, .4))] + [('canonical', 1e11, 5.41, *V, 'two', 2., *N, .1, 45), ('canonical', 1e11, 5.41, *V, 'two', 2., *N, .6, 45)],
         'spread': [('canonical', M, 5.41, *V, 'two', 2., *N, *T, c) for M in (1e11,) for c in (300, 1000)] + [('canonical', M, 5.41, *V, 'two', 2., *N, *T, 0, c) for M in (1e11, 1e10) for c in (1, 3, 10, 30, 100)],
         'rest': [(f, 1e11, 5.41, *V, 'stiff', 2., *N, *T) for f in A0] + [('canonical', 1e11, 5.41, *V, 'on', 2., *N, *T)] + [('canonical', 1e11, 5.41, *V, 'two', z, *N, 0., 45) for z in (-.5, -.35, -.2)]}[w]
    with ThreadPoolExecutor(8) as ex:
        for o in ex.map(go, J): show(o, w in ('vote', 'more', 'rest'))
