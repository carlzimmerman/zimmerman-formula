"""Second program for LINE_WEIGH.md: ../second_kick.py (fixed radii, own solver) with the switch that weighs all matter. Shares no code with weigh.c: the reading is a soft (Gaussian) average of ln m and of its slope on the fixed radii, the push is the transposed average, e' is taken from the energy by differences.
python3 -W ignore second_weigh.py known | same | <row> [<footing>]      rows as in runs_weigh.py -> _external_data/one_pull_settled_weigh/two_<row>.npz : radius, ordinary pull, cold pull, the law's extra, place settled, switch, push"""
import math, os, pathlib, sys
from multiprocessing import Pool
import numpy as np
HW = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HW.parent / 'second_kick.py'; t = p.read_text(); _me = __file__; __file__ = str(p); exec(compile(t[:t.index("def one(j):")], str(p), 'exec')); __file__ = _me
OUT = HW.parents[5] / '_external_data' / 'one_pull_settled_weigh'; LM = np.arange(9., 12.01, .25); g_ = 4.30091e4; NW = int(os.environ.get('NW', 6))
BASE = dict(lo=12.5, hi=13.28, wid=1 / 3, push=1, sub=8, spin=.5, nb=160, nd=500, nr=160, v=300., when=None)
ROWS = dict(main={}, narrow=dict(wid=1 / 6, nd=2000, nr=260), broad=dict(wid=2 / 3), before=dict(lo=12.75, hi=13.25), v250=dict(v=250.), v350=dict(v=350.), early=dict(when=4.), late=dict(when=1.), fine=dict(nr=260), nopush=dict(push=0),
    compact=dict(spin=.002), compact_nopush=dict(spin=.002, push=0), compact_off=dict(spin=.002, lo=99., hi=99.), compact_before=dict(spin=.002, lo=12.75, hi=13.25), compact_narrow=dict(spin=.002, wid=1 / 6, nd=2000, nr=260), off=dict(lo=99., hi=99., sub=1), compact_shells=dict(spin=.002, nb=320, nd=2000), mixed=dict(spin=-.002, nb=320, nd=2000), middling=dict(spin=.03, nb=320, nd=2000))
class Weigher:
    """the switch and its push on radii evenly spaced in ln r; masses in 1e10 Msun"""
    def __init__(s, r, a0, lo, hi, wid, push):
        n = len(r); s.r, s.a0, s.lo, s.hi, s.on = r, a0, (lo - 10) * math.log(10), (hi - 10) * math.log(10), push; s.d = math.log(r[1] / r[0]); x = np.log(r); K = np.exp(-(x[:, None] - x[None])**2 / (2 * (wid**2 / 12))); s.W = K / K.sum(1, keepdims=True); D = np.zeros((n, n)); i = np.arange(1, n - 1); D[i, i + 1], D[i, i - 1] = .5 / s.d, -.5 / s.d; D[0, :2] = -1 / s.d, 1 / s.d; D[-1, -2:] = -1 / s.d, 1 / s.d; s.WD = s.W @ D
    def read(s, m):
        l = np.log(m); s.a = s.WD @ l; return s.W @ l - 2 * np.log(np.maximum(np.abs(1 - s.a / 3), 1e-6))
    def switch(s, m):
        if s.lo > 100: s.ds = 0 * s.r; return 0 * s.r + 1
        y = np.clip((s.read(m) - s.lo) / (s.hi - s.lo), 0, 1); s.ds = -6 * y * (1 - y) / (s.hi - s.lo); return 1 - y * y * (3 - 2 * y)
    def energy(s, h, A, gc): a = s.a0 * np.maximum(2 * h - 1, 0); return np.minimum(1, 2 * h) * A * gc - np.where(a > 0, a * A - a * a * np.log1p(A / np.maximum(a, 1e-9 * s.a0)), 0)
    def push(s, m, q, A, gc):
        """extra pull inward on all matter; call switch(m) first"""
        if not s.on or s.lo > 100: return 0 * s.r
        S = 1 - 0 * s.r; y = np.clip((s.read(m) - s.lo) / (s.hi - s.lo), 0, 1); S = 1 - y * y * (3 - 2 * y); A = np.abs(A); e = 1e-5; h = q * S; u = (s.energy(h + e, A, gc) - s.energy(h - e, A, gc)) / (2 * e) * q * s.ds; f = u * s.r**3; z = 3 - s.a; z = np.where(np.abs(z) < 3e-6, 3e-6, z); return -(f @ s.W + (f * 2 / z) @ s.WD) / (g_ * m * s.r)
def weighed(k):
    s = kicked(k['v'])
    def R(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (s.count(a), a); s = s.replace(a, b)
    R('q2 = 0 * r; aq =', f'q2 = 0 * r; sw = 0 * r + 1; kg = 0 * r; WG = Weigher(r, a0, {k["lo"]!r}, {k["hi"]!r}, {k["wid"]!r}, {k["push"]}); aq =')
    R('* np.minimum(1, 2 * q2)\n', '* np.minimum(1, 2 * q2 * sw)\n'); R('* np.minimum(1, 2 * q2); st', '* np.minimum(1, 2 * q2 * sw); st'); R('np.maximum(2 * q2 - 1, 1e-4)', 'np.maximum(2 * q2 * sw - 1, 1e-4)'); R('(A * q2 * gc)[1:] + (A * q2 * gc)[:-1]', '(A * q2 * sw * gc)[1:] + (A * q2 * sw * gc)[:-1]')
    R('> gc * (gb - Ol * HH**2 * r + gc / 2)', '> np.minimum(1, 2 * sw) * gc * (gb - Ol * HH**2 * r + np.minimum(1, 2 * sw) * gc / 2)'); R('+ kick(ip(P4, gb + gc) / P4, P4)', '+ kick(ip(P4, gb + gc) / P4, P4) + ip(P4, kg)')
    R('X.copy())); rows', 'X.copy(), sw.copy(), kg.copy())); rows'); R('        Kp = K; ip =', '        sw = WG.switch((gb + gc) * r2 / g_); kg = WG.push((gb + gc) * r2 / g_, q2, A, gc)\n        Kp = K; ip =')
    # matter takes k['sub'] steps inside one of the clock's; the new push on all of it
    R('+ kick(pb / Rb, Rb)\n', '+ kick(pb / Rb, Rb) + f_(Rb, kg)\n'); R(' / Rc**3, Rc); Vc', ' / Rc**3, Rc) + f_(Rc, kg); Vc'); R('.5 * pb[nw] * Rb[nw]**3', (f'{k["spin"]!r}' if k['spin'] > 0 else f'np.where(mb[nw] < .5 * Mt, {-k["spin"]!r}, .5)') + ' * pb[nw] * Rb[nw]**3')
    if k['spin'] < .3: R('/ Rb**2; pb = pb', '* Rb / (Rb**2 + 1)**1.5; pb = pb'); R('on * Lb / Rb**3', 'on * Lb * Rb / (Rb**2 + 1)**2')      # own pull softened inside 1 kpc, as in weigh.c's compact rows
    a, b = s.index('        fell = np.isfinite(tb)'), s.index('        gb, gc = g_ * inside(r, Rb'); L = s[a:b].rstrip('\n').split('\n'); import re; s = s[:a] + f'        dts = dt / {k["sub"]}\n        for _k in range({k["sub"]}):\n' + '\n'.join('    ' + re.sub(r'\bdt\b', 'dts', l) for l in L) + '\n' + s[b:]
    return s
def one(j):
    f, lm, zc, o = j; k = dict(BASE, **o); av, sys.argv = sys.argv, ['x']; ns = {'__name__': 'x', 'KEEP': [], 'TRACK': [], 'Weigher': Weigher}; exec(compile(weighed(k), 'second', 'exec'), ns); sys.argv = av; J_ = (f, 10**lm, 5.41, 10., .1, 1, zc, k['nb'], k['nd'], k['nr'])
    try: o = ns['collapse'](J_)
    except (ValueError, FloatingPointError): o = (J_, None, (max((x[0] for x in ns['KEEP']), default=0) and 1 / (1 + ns['KEEP'][-1][0])) * 13.8, 0, 0, 0)      # a run whose numbers run off to infinity counts as stopped; the time given is only a lower bound
    return j, o, ns['KEEP'], ns['TRACK']
def step(K, z):
    """greatest step of the push's potential from 10 kpc to the zone's edge, as a speed"""
    for x in K:
        if x[0] == z: r, q, kg = x[1], x[4], x[7]; e = edge(r, q); w = (r > 10) & (r < max(e, 11)); y = np.append(0, np.cumsum((kg[w][1:] + kg[w][:-1]) / 2 * np.diff(r[w]))); return math.sqrt(2 * np.ptp(y))
    return math.nan
zg = lambda m: float(np.interp(m, [9, 10, 11, 12], [2.5, 2, 2, 1.5]))
if __name__ == '__main__' and mine[0] == 'known':
    r = np.geomspace(3, 7000, 1200); a0 = 9.3603e-11 * 3.0856776e19 / 1e6; mb = lambda x: 30 * x * x / (x + 8)**2; mc = lambda x: 700 * (np.log(1 + x / 60) - x / (60 + x)) / (math.log(1 + 500 / 60) - 500 / 560); m = mb(r) + mc(r); gb, gc = g_ * mb(r) / r**2, g_ * mc(r) / r**2; A = gb + .7 * gc; w = Weigher(r, a0, 12.5, 13.28, 1 / 3, 1); S = w.switch(m); k = w.push(m, 0 * r + 1, A, gc); a = np.gradient(np.log(m), np.log(r)); i = (r > 6) & (r < 3000)
    print(f'(b) reading against the local one, smooth lump: worst {np.abs(np.exp(w.read(m) - np.log(m / (1 - a / 3)**2)) - 1)[i].max():.4f}')
    for x0 in (60, 96, 154, 246, 393, 629):
        x1 = x0 * 1.06; E = []; mu = 1e-3
        for y in (x0, x1): q = m + mu * (r >= y); h = w.switch(q); E.append((w.energy(h, A, gc) * r**3).sum() * w.d / g_)
        n = np.flatnonzero((r >= x0) & (r < x1)); print(f'(c) a shell moved from {x0} to {x1:.0f} kpc: extra pull from the energy added up again {(E[1] - E[0]) / mu / (r[n[-1] + 1] - r[n[0]]) * 1.022712**2:+.4e}, from the program {k[n].mean() * 1.022712**2:+.4e} (kpc per billion years squared, as weigh.c gives it)')
if __name__ == '__main__' and mine[0] != 'known':
    n = mine[0]; FT = mine[1:] or ['canonical', 'alt']; OUT.mkdir(exist_ok=True); out = {}
    if n == 'same':      # mark at infinity against ../second_kick.py itself
        with Pool(NW) as p: Q = {j[1]: K for j, o, K, _ in p.imap(one, [('canonical', x, zg(x), ROWS['off']) for x in (10., 11.)])}
        for x in (10., 11.):
            av, sys.argv = sys.argv, ['x']; ns = {'__name__': 'x', 'KEEP': [], 'TRACK': []}; exec(compile(kicked(300.), 'second', 'exec'), ns); sys.argv = av; ns['collapse'](('canonical', 10**x, 5.41, 10., .1, 1, zg(x), 160, 500, 160)); a, b = ns['KEEP'][-1], Q[x][-1]; w = (a[1] > 10) & (a[1] < 1000); print(f'(a) mark at infinity, 10^{x:g} Msun: pull today against ../second_kick.py, 10 to 1,000 kpc, worst {np.abs((b[2] + b[3] + b[5]) / (a[2] + a[3] + a[5]) - 1)[w].max():.5f} (line 0.01)', flush=True)
        sys.exit()
    print(f'== {n}: {ROWS[n] or "the graded clock"}', flush=True); J = [(f, float(x), ROWS[n].get('when') or zg(x), ROWS[n]) for f in FT for x in LM]
    with Pool(NW) as p:
        for j, o, K, Tq in p.imap(one, J, chunksize=1):
            k = f'{j[0]} {j[1]:.2f}'
            if o[1] is None: print(f'[{j[0]}] 10^{j[1]:g} Msun: STOPS at {o[2]:.2f} billion years', flush=True); continue
            m, sd = o[1][1:3]; late = [t for t in Tq if t[0] > 8.6]
            for z, r, gb, gc, q, X, sw, kg in K:
                if z in (.2, 0.): out[f'{k} {z:g}'] = np.column_stack([r, gb, gc, X, q, sw, kg])
            out[f'{k} sum'] = np.array([*np.column_stack([m[:3], sd[:3]]).ravel(), *o[1][3], max(t[3] for t in late), step(K, .2), step(K, 0.), max((r[q > .5].max() if (q > .5).any() else 0) for z, r, gb, gc, q, X, sw, kg in K if z == .2)])
            print(f'[{j[0]}] 10^{j[1]:g} Msun ({o[3]} steps, {o[4]} poor, {o[5]:.0f} s): pull over the law\'s at 30, 100, 300 kpc ' + ', '.join(f'{a:.2f} +- {b:.2f}' for a, b in zip(m[:3], sd[:3])) + '; turn-round of a tenth, half, whole ' + ', '.join(f'{x:.2f}' for x in o[1][3]) + f'; most pull over the larger of the two {max(t[3] for t in late):.2f}; zone ends z = 1, .5, .2, 0: ' + ', '.join(f'{edge(x[1], x[4]):.0f}' for x in K if x[0] <= 1) + f'; push from 10 kpc to the edge, as a speed: z = 0.2: {step(K, .2):.0f}, z = 0: {step(K, 0.):.0f} km/s', flush=True)
    a = OUT / f'two_{n}.npz'; old = dict(np.load(a)) if a.exists() else {}; np.savez_compressed(a, **dict(old, **out))
