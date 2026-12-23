"""GWP2B hostile question 1: when is the heap laid down? Coarse, X-COP kind, history 0.4, no vote. python3 youth.py -> youth.out"""
from model import *
out = open('youth.out', 'w')
def say(x): print(x, flush=True); out.write(x + '\n')
t = np.arange(1, 12.1, 1.); I = [1, 2, 3, 4]
say('per time in Gyr: cold mass (1e12 Msun) inside 100 / 150 / 200 / 300 kpc and random speed s (km/s) at 100 / 300 kpc')
for nm, kw, tau in (('one switch', {}, 2.), ('no push, no loss', dict(push=0), 0.)):
    for f in (A0 if not kw else ['canonical']):
        o = cluster('XCOP', f, tau, .35, .4, n=8000, no=2000, eta=.1, ts=t, **kw); m = o[0] * A0[f] * RAD ** 2 / G
        say(f'{nm} {f}'); [say(f'  {t[i]:4.0f}: ' + ' / '.join(f'{m[i, j]:.1f}' for j in I) + f' | {o[5][i, 1]:.0f} / {o[5][i, 4]:.0f} | on the law it would be at 100, 300 kpc: {Klaw(o[1][i, 1]) * A0[f] * 1e4 / G:.1f}, {Klaw(o[1][i, 4]) * A0[f] * 9e4 / G:.1f}') for i in range(len(t))]
