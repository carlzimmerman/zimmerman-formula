"""KNP1B second stage, known answers. python3 -B known2.py -> known2.out; exit 0 if all pass (a sabotage passes when it is refused)"""
import re, subprocess, sys
import numpy as np
from scipy.optimize import brentq
from model import *
import model as M, grid, groups, score, galrun
bad = 0; out = open(os.path.join(HERE, 'known2.out'), 'w')
def say(c, x): global bad; bad += not c; x = ('PASS  ' if c else 'FAIL  ') + x; print(x, flush=True); out.write(x + '\n'); out.flush()
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-o', os.path.join(EXT, 'gal'), os.path.join(HERE, 'gal.c')])
# (b) the push of the shell program, root found apart; units kpc, Gyr, 1e12 Msun
rng = np.random.default_rng(20261225); n = 4000; a = np.exp(rng.uniform(np.log(1 / 31), 0, n)); r = np.exp(rng.uniform(np.log(10), np.log(4000), n)); D = np.exp(rng.uniform(np.log(1e-2), np.log(300), n))
e = np.sqrt(Om / a ** 3 + 1 - Om); near = rng.random(n) < .4; D[near] = (.08 / 1.08 * e * np.exp(rng.uniform(-.2, 1.5, n)))[near]; t = 2 / (3 * M.H0 * np.sqrt(1 - Om)) * np.arcsinh(np.sqrt((1 - Om) / Om) * a ** 1.5)
def push(D, e, p):
    s = e ** p; x, x0 = D / s, .08 / 1.08 * e / s
    return 0. if x <= x0 else s * brentq(lambda E: max(x0, E / (1 + E)) + .003 * E - x, 0, x / .003 + 1, xtol=1e-15, rtol=1e-15, maxiter=500)
def test(foot, p, sab=0):
    A = A0[foot]; q = P(G, A, OL, M.H0, Om, RC * Ob * 5.41, .003, .08 / 1.08, 0., .35, 10., 1., 1., M.H0, .05, 0., 1., .02, krate(500., 2), 900 * VK, .05, 1, 1., p, 1, 1, 1, 1, 0, 0, 2, 0, 0, 0, 0, 1, sab)
    C_ = (D * A * r * r + G * 4 * np.pi / 3 * RC * Ob * 5.41 / a ** 3 * r ** 3) / G; o, k = np.zeros(n), np.zeros(n); lib.probe(M.C.byref(q), n, ptr(t), ptr(r), ptr(C_), ptr(o), ptr(k))
    w = np.array([push(*z, p) for z in zip(D, e)]); return np.max(np.abs(o / A - w) / (1 + w)), np.max(np.abs(k * e / (500 * CMG * 200 * VK) - 1))
for f in A0:
    for p in (0., .5, 1.): d, k = test(f, p); say(d < 1e-9 and k < 1e-12, f'shell program, {f}, p {p:g}: push against a root found apart, largest difference {d:.1e} (4000 fluxes and epochs); rate against K/e {k:.1e}')
    d, k = test(f, 1., 1); say(d > 1e-9, f'shell program, {f}, SABOTAGE, threshold not divided: refused, difference {d:.1e}')
# (c) gas at rest, full stops
def gas(q, z, rt):
    N, mc, s, h, T = 20000, 4e12, 100., 1e-3, 20000; o = subprocess.run([os.path.join(EXT, 'gal')] + f'test=7 n={N} k=500 cm={mc:g} s={s:g} trials={T} wb=1e27 fi=1 q={q} p=1 rate={rt} za={z:.17g}'.split(), capture_output=True, text=True).stdout
    g = lambda w: float(re.search(w + r' (\S+)', o[o.index('GAS13'):])[1]); E = np.sqrt(.0224 * 6.41 / .674 ** 2 / z ** 3 + 1 - .0224 * 6.41 / .674 ** 2)
    want = T * h * .5 * N * (N - 1) * 500 * 2.0891e-10 * 200 * 1.022712 / E * (mc / N) / (4 * np.pi / 3 * (330.75 ** 3 - 300. ** 3)); return g('soft') / want, g('warmth'), g('off'), E
om = .0224 * 6.41 / .674 ** 2; half = (om / (4 - 1 + om)) ** (1 / 3)
for q in (1, .45):
    for z in (1., half): x, w, off, E = gas(q, z, 1); say(abs(x - 1) < .03 and abs(w - 1) < .03 and off == 0, f'gas at rest, q {q}, expansion {E:.3f} x today: meetings over textbook {x:.4f}; warmth per touch over 1.5 s^2 q(2-q) {w:.4f}; steps of 20000 where motion lost and warmth gained differ by more than 1e-9 of the motion: {off:.0f}')
x, w, off, E = gas(1, half, 0); say(abs(x - 1) > .03, f'gas at rest, SABOTAGE, rate left constant at {E:.3f} x today: refused, meetings over textbook {x:.4f}')
# (d) grading
o = open(os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking', 'clusters.out')).read().split('\n'); i = [k for k, l in enumerate(o) if l.startswith('====')]
for f, k in zip(A0, i):
    c = score.hist('vote', f); L = score.line(c); say(L in o[k + 1], f'{f}: the copied grading prints GWP14B\'s cluster line for its vote, every number')
g = open(os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking', 'groups.out')).read()
for f in A0: x = [groups.miss('vote', st, f, .4)[0] for st in (1, 2)]; say(f'{f} vote e 0.4: gas alone {x[0]:+.3f}, doubled {x[1]:+.3f}' in g, f'{f}: the copied grading gives GWP14B\'s group misses')
# (a) switches off
b = cluster('CLASH', 'alt', .25, **grid.setting('alt', {})); d = np.load(grid.name('CLASH', 'alt', .25, 'vote')); say(np.array_equal(b[0], d['K']) and np.array_equal(b[1], d['b']), 'switches off: a stored cluster comes back, every number')
tb, Mt = groups.body(1)[:2]; b = cluster('XCOP', 'canonical', .25, table=tb, Mt=Mt, Rb0=2000., R=groups.GRID, z=.02, **grid.setting('canonical', {})); d = np.load(groups.fn('vote', 1, 'canonical', .25)); say(np.array_equal(b[0], d['K']), 'switches off: a stored group comes back, every number')
old = {tuple(l.split('|')[1:4]): l.rstrip('\n').split('|')[4] for l in open(os.path.join(grid.OLD, 'gal_vote.txt'))}
for f, m, h_ in (('canonical', '1e9', 3), ('alt', '3e11', 9)): say(galrun.one(f, m, h_, []) == old[f, m, str(h_)], f'switches off: stored galaxy {m} Msun {f}, history {h_}, comes back, every digit')
sys.exit(bad > 0)
