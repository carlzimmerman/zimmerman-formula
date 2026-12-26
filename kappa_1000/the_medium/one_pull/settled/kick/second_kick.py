"""Second program for LINE_KICK.md: ../second_settled.py (fixed radii, own solver, both repairs) with the kick and its price. Shares no code with kick.c. python3 -W ignore second_kick.py test | sums <v_k> [<v_k> ...] | heavy <v_k> [<v_k> ...] | runs <v_k> | read"""
import math, pathlib, sys
from multiprocessing import Pool
import numpy as np
HK = pathlib.Path(__file__).resolve().parent; av, sys.argv = sys.argv, ['x', '', 'mended']; __file__, _f = str(HK.parent / 'second_settled.py'), __file__; _t = pathlib.Path(__file__).read_text(); exec(compile(_t[:_t.index('if __name__ == "__main__" and WORD == "sums"')], 'second_settled', 'exec')); sys.argv = av; __file__ = _f
STORE = HK.parents[4] / '_external_data' / 'one_pull_settled_kick'; TM = 100 * .315 * .0674**2      # the mark as a tide, (km/s/kpc)^2
def kicked(vk):
    s = source()
    def R(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (s.count(a), a); s = s.replace(a, b)
    R('def inside(x, R, d, tt, part):', f'EP = 1.5 * {TM!r} * {float(vk)!r}**2; ramp = lambda T: np.clip((T / {TM!r} - .9) / .2, 0, 1); kick = lambda T, x: EP * np.interp(x, r, q2) / (.2 * {TM!r}) / x * (np.abs(T / {TM!r} - 1) < .1)\n    def inside(x, R, d, tt, part):')
    R('/ Rb**2 + f_(Rb, X)\n', '/ Rb**2; pb = pb + f_(Rb, X) + kick(pb / Rb, Rb)\n'); R('Vc = Vc + dt * (-pc +', 'pc = pc + kick(g_ * (self_(Rc, dc) + inside(Rc, Rb, db, t, fb)) / Rc**3, Rc); Vc = Vc + dt * (-pc +')
    R('((dens > 220) | (q2 > .5))', '((EP * ramp((gb + gc) / r) > gc * (gb - Ol * HH**2 * r + gc / 2)) | (q2 > .5))')
    R('ratio = tot / law(ob, a0)', 'ratio = (tot + kick(ip(P4, gb + gc) / P4, P4)) / law(ob, a0)')
    return s
def one(j):
    f, lm, sh, zc, nr, vk = j; av, sys.argv = sys.argv, ['x']; ns = {'__name__': 'x', 'KEEP': [], 'TRACK': []}; exec(compile(kicked(vk), 'second', 'exec'), ns); sys.argv = av; o = ns['collapse']((f, 10**lm, sh, 10., .1, 1, zc, 160, 500, nr)); return j, o, ns['KEEP'], ns['TRACK']
LM = np.arange(9., 12.01, .25); W = sys.argv[1] if len(sys.argv) > 1 else ''
if __name__ == '__main__' and W == 'test':      # a body falls through a still edge of a point mass: what it gains, by this program's kick
    for vk in (100., 300.):
        EP, m = 1.5 * TM * vk**2, 154.; x, u, h = 600., 0., 1e-4; e0 = -g_v * m / x if (g_v := 4.30091e4) else 0
        while g_v * m / x**3 < 1.15 * TM: T = g_v * m / x**3; u -= h * (g_v * m / x**2 + (EP / (.2 * TM) / x if abs(T / TM - 1) < .1 else 0)); x += h * u
        print(f'v_k {vk:.0f}: gained {(u * u / 2 - g_v * m / x - e0) / (vk * vk / 2):.4f} of v_k^2/2')
if __name__ == '__main__' and W in ('sums', 'heavy'):
    with Pool(6) as p:
        for j, o, K, Tq in p.imap(one, [(f, m, s, 2., 160, float(v)) for v in sys.argv[2:] for m, s in ((11., 5.41), (10., 5.41), (11., 29.)) for f in ('canonical', 'alt')] if W == 'sums' else [('canonical', m, 5.41, z, 160, float(v)) for v in sys.argv[2:] for m, z in ((11.5, 1.75), (12., 1.5), (13., 1.), (14., .67))]):
            if o[1] is None: print(j, f'STOPS at {o[2]:.2f} Gyr', flush=True); continue
            m, sd = o[1][1:3]; late = [t for t in Tq if t[0] > 8.6]; h = [t[0] for t in Tq if t[4] > 3 and t[0] > 3]
            print(f'{j[0]}, 1e{j[1]:g} Msun, cold {j[2]:g}, v_k {j[5]:.0f} [{o[3]} steps, {o[4]} poor, {o[5]:.0f} s]: pull with the kick over the law\'s from z = 0.5 on, 30, 100, 300 kpc: ' + ', '.join(f'{a:.2f} +- {b:.2f}' for a, b in zip(m[:3], sd[:3])) + '; zone ends, z = 2, 1, .5, .2, 0: ' + ', '.join(f'{edge(k[1], k[4]):.0f}' for k in K if k[0] <= 2) + '; turn-round of a tenth, half, whole ' + ', '.join(f'{x:.2f}' for x in o[1][3]) + f' Gyr; at most {max(t[3] for t in late):.2f} times the larger of the two' + (f'; holes from {h[0]:.1f} to {h[-1]:.1f} Gyr' if h else '; no holes'), flush=True)
if __name__ == '__main__' and W == 'runs':
    J = [(f, float(m), s, float(np.interp(m, [9, 10, 11, 12], [2.5, 2, 2, 1.5])), 160, float(sys.argv[2])) for f in ('canonical', 'alt') for s in (5.41, 29.) for m in LM]; out = {}; STORE.mkdir(exist_ok=True)
    with Pool(8) as p:
        for j, o, K, _ in p.imap(one, J, chunksize=1):
            k = [x for x in K if x[0] == .2]
            if not k: print('no answer', j[:3], flush=True); continue
            z, r, gb, gc, q, X = k[0]; out[f'{j[0]} {j[2]:g} {j[1]:.2f}'] = np.column_stack([r, (gb + gc) * r * r / 4.30091e4, np.full(len(r), r[np.nonzero(q > .5)[0][-1]] if (q > .5).any() else 0.), q])
    np.savez_compressed(STORE / 'second.npz', **out)
    for f in ('canonical', 'alt'):
        for s in (5.41, 29.): print(f'{f}, cold {s:g}: settled zone ends at z = 0.2, kpc: ' + ', '.join(f'{m:.2f}: {out[f"{f} {s:g} {m:.2f}"][0, 2]:.0f}' for m in LM if f'{f} {s:g} {m:.2f}' in out))
if __name__ == '__main__' and W == 'read':
    t = (HK.parents[1] / 'light' / 'second_light.py').read_text(); a = "'one_pull_light' / 'second_runs.npz'); T"; assert t.count(a) == 1; t = t.replace(a, "'one_pull_settled_kick' / 'second.npz'); T")
    for a, b in (("def light(m, a0, re, r, M, on=1.):", "def light(m, a0, re, r, M, on=1., Q=None):"), ("np.where(x < re, i,", "np.where((x < re) & (True if Q is None else np.interp(x, r, Q) > .5), i,"), ("[0, 2], q[:, 0], q[:, 1])", "[0, 2], q[:, 0], q[:, 1], 1., q[:, 3])")): assert t.count(a) == 1, a; t = t.replace(a, b)      # the outer edge, and ordinary gravity in any gap
    __file__ = str(HK.parents[1] / 'light' / 'second_light.py'); sys.argv[1:] = ['read']; exec(compile(t, 'second_light', 'exec'))
