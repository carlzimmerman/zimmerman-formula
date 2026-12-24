"""KNP1B known answers. python3 -B known.py -> known.out; exit 0 if all pass (the sabotage counts as passed when it is refused)"""
import os, subprocess, sys
import numpy as np
from scipy.optimize import brentq
from galrun import E, HERE, one
bad = 0; out = open(os.path.join(HERE, 'known.out'), 'w')
def say(c, x): global bad; bad += not c; x = ('PASS  ' if c else 'FAIL  ') + x; print(x, flush=True); out.write(x + '\n'); out.flush()
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-o', os.path.join(E, 'gal'), os.path.join(HERE, 'gal.c')])
# (b) the push, solved apart. Units kpc, Gyr, Msun
G, FC, S2, KP = 4.49852e-6, 5.41, 3.15576e16, 3.08568e19
H0 = 67.4 * S2 / KP; OM = .0224 * (1 + FC) / .674 ** 2; Hz = lambda a: np.sqrt(OM / a ** 3 + 1 - OM)
rng = np.random.default_rng(20261224); n = 4000
a = np.exp(rng.uniform(np.log(1 / 41), 0, n)); r = np.exp(rng.uniform(np.log(.5), np.log(3000), n)); D = np.exp(rng.uniform(np.log(1e-2), np.log(300), n))
near = rng.random(n) < .4; D[near] = (.08 / 1.08 * Hz(a) * np.exp(rng.uniform(-.2, 1.5, n)))[near]   # many round the threshold
def push(D, e, p):
    s = e ** p; x, x0 = D / s, .08 / 1.08 * e / s
    g = lambda E: max(x0, E / (1 + E)) + .003 * E - x
    return 0. if x <= x0 else s * brentq(g, 0, x / .003 + 1, xtol=1e-15, rtol=1e-15, maxiter=500)
def test(foot, a0, p, sab=0, rate=0):
    A = a0 * S2 ** 2 / KP; e = Hz(a); C = (D * A * (r * r + .01) + OM * FC / (1 + FC) * .5 * H0 ** 2 / a ** 3 * r ** 3) / G
    o = subprocess.run([os.path.join(E, 'gal'), 'test=9', f'a0={a0}', f'p={p}', f'sab={sab}', f'rate={rate}', 'k=500', 'q=.15', 'wb=900'], input=''.join(f'{x:.17g} {y:.17g} {z:.17g}\n' for x, y, z in zip(a, r, C)), capture_output=True, text=True).stdout
    o = np.array([l.split() for l in o.split('\n') if l], float); want = np.array([push(*z, p) for z in zip(D, e)])
    k = 500 * 2.0891e-10 * 200 * 1.022712 / (e if rate else 1)
    return np.max(np.abs(o[:, 0] / A - want) / (1 + want)), np.max(np.abs(o[:, 1] / k - 1)), int((want == 0).sum())
for foot, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    for p in (0, .5, 1, .25, .75):
        d, k, z = test(foot, a0, p, rate=int(p == 0)); say(d < 1e-9 and k < 1e-12, f'{foot} p {p}: push against the formula solved apart, largest difference {d:.1e} (4000 fluxes and epochs, {z} below the threshold); strength of meetings{" falling as 1/H" if p == 0 else ""} {k:.1e}')
    for p in (.5, 1):
        d, k, z = test(foot, a0, p, sab=1); say(d > 1e-9, f'{foot} p {p}: sabotage, threshold not divided by e^p: refused, difference {d:.1e}')
# (a) switches off: GWP14B's stored runs
OLD = {tuple(l.split('|')[1:4]): l.rstrip('\n').split('|')[4] for l in open(os.path.join(E, '..', 'gwp14b', 'gal_vote.txt'))}
for foot in ('canonical', 'alt'): say(one(foot, '3e11', 3, []) == OLD[foot, '3e11', '3'], f'{foot}: switches off, history 3 of 3e11 Msun: GWP14B\'s stored line comes back, every digit')
sys.exit(bad > 0)
