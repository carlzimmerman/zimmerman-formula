"""TCL2 blind, NO VOTE: weak places of the page's model. python3 probes.py -> probes.out (written after the main numbers were seen)"""
import os
import model as M
from model import *
OUT = open(os.path.join(HERE, 'probes.out'), 'w')
def say(s): print(s, flush=True); OUT.write(s + '\n')
NS = dict(n=20000, no=4000, eta=.05)
q = lambda o: o[0] / Klaw(o[1])
x = np.linspace(0, 2000, 16001)
say('1. Another body shape (same outer mass), X-COP kind, canonical, e 0.4: k_run at 50, 100, 300, 1000 kpc')
for nm, tb in (('page', None), ('mass as r everywhere (4 times more inside 100 kpc)', x / 2000), ('mass as r^2 (5 times less inside 100 kpc)', (x / 2000) ** 2)):
    for tau in (0., 4.):
        for j in (.05, .35):
            o = cluster('XCOP', 'canonical', tau, j, .4, table=tb, **NS); say(f'   {nm}, tau {tau or "none"}, j {j}: ' + ' '.join(f'{v:.2f}' for v in np.log(q(o).mean(0))[[0, 1, 4, 7]]))
say('2. How fast does cold matter move at the end? mass-weighted rms radial speed (km/s) and share of mass inside 500 kpc, and at 1000 to 2000 kpc, X-COP kind, canonical, e 0.4, j 0.2')
for nm, kw in (('no push', dict(tau=0., push=0)), ('push, tau none', dict(tau=0.)), ('push, tau 4', dict(tau=4.)), ('push, tau 0.5', dict(tau=.5))):
    o = cluster('XCOP', 'canonical', j=.2, e=.4, full=True, **kw, **NS); r, v, m, _ = o[5]; s = []
    for a, b in ((10, 200), (200, 500), (1000, 2000)):
        w = (r > a) & (r < b); s.append(f'{a}-{b} kpc: {np.sqrt((m[w] * v[w] ** 2).sum() / m[w].sum()) * KPC / GYR / 1e3:.0f}')
    say(f'   {nm}: ' + ', '.join(s) + f'; cold mass inside 2000 kpc {m[r < 2000].sum():.0f}')
say('3. A core at rest with f times the law inside 300 kpc, round the X-COP body in a space that stands still: K/K_law at 100 kpc after 0.1, 0.3, 1, 3, 5 Gyr, and largest after 1 Gyr')
f = body_table('XCOP'); Mt = 144.; a0 = A0['canonical']; g = np.geomspace(10, 3000, 6000)
bb = G * Mt * np.interp(g, x, f) / (a0 * g * g)
for fac in (1.5, 2.2):
    for tau in (0., 4., .5):
        K = Klaw(bb) * np.where(g < 300, fac, 1); mm = np.maximum.accumulate(K * a0 * g * g / G); n = 12000
        E = np.linspace(mm[0], mm[-1], n + 1); mid = .5 * (E[1:] + E[:-1]); m = np.diff(E); m[0] += mm[0]
        r = np.interp(mid, mm + np.arange(6000) * 1e-12, g); ts = np.linspace(0, 5, 501)
        p = P(G, a0, 0, H0, Om, 0, .003, .08 / 1.08, 0, tau, 0., 10., Mt, 2000., H0, .05, 0., 5., .05, .02, 1, 1, 0, 1)
        o = call(p, r, np.zeros(n), m, np.zeros(n), np.array([5.]), np.zeros(1), np.array([Mt]), f, ts, [100.]); y = q(o)[:, 0]
        say(f'   f {fac}, tau {tau or "none"}: ' + ' '.join(f'{y[i]:.2f}' for i in (10, 30, 100, 300, 500)) + f'; largest {y[100:].max():.2f}, mean {y[100:].mean():.2f}')
OUT.close()
