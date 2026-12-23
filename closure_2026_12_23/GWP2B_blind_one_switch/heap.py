"""GWP2B hostile question 1: the heap against real clusters, by radius. No vote. python3 heap.py -> heap.out
Top: real minus run in ln K at each radius, and C there. Shape: the same after taking off the best constant per kind over 50 to 300 kpc (a common error of the masses cannot make a shape),
with the clusters' own errors of the mean plus a floor of 0.05 in ln K; chi2 over 5 radii less 1. Below: where the heap is, against the control."""
from score import *
from model import VK, G
out = open('heap.out', 'w')
def say(x): print(x); out.write(x + '\n')
I = [0, 1, 2, 3, 4]
for f in A0:
    say(f'==== {f}: radii 50 100 150 200 300 kpc')
    for v in ('vote', 'ctrl'):
        for e in EE:
            if any(load('f', v, k, f, e) is None for k in KIND): continue
            K = {k: [kr('f', v, k, f, e, r) for r in RAD[:5]] for k in KIND}; s = ''
            for k, m in (('XCOP', 'X'), ('CLASH', 'C')):
                q = [real(f, r)[m] for r in RAD[:5]]; d = np.array([a['k'] - b for a, b in zip(q, K[k])]); w = np.array([1 / (a['own'] ** 2 + .05 ** 2) for a in q]); c = (w[I] * d[I]).sum() / w[I].sum()
                s += f' | {k} ' + ' '.join(f'{x:+.2f}' for x in d) + f'; shape chi2 {(w[I] * (d[I] - c) ** 2).sum():.1f} of 4, constant {c:+.2f}'
            say(f'{v} e {e}: C ' + ' '.join(f"{stat(f, K['XCOP'][i], K['CLASH'][i], RAD[i])[1]:+.1f}" for i in range(5)) + s)
say('\nzone kpc: cold mass over the control\'s | share of it with s > 250 | mean push/pull | mean F (final snapshot)')
for f in A0:
    for e in EE:
        for k in KIND:
            x, y = load('f', 'vote', k, f, e), load('f', 'ctrl', k, f, e)
            if x is None or y is None: continue
            d, c = x[3], y[3]; r, m = d['r'], d['m']; q = np.argsort(r); Mc = np.zeros(len(r)); Mc[q] = np.cumsum(m[q]); pull = G * Mc / r ** 2 + np.interp(r, RAD, d['b'][-1]) * A0[f]; s = f'{f} e {e} {k}: '
            for a, z in ((10, 50), (50, 100), (100, 200), (200, 300), (300, 500), (500, 1000), (1000, 2000)):
                w = (r > a) & (r < z); av = lambda t: (m[w] * t).sum() / m[w].sum(); s += f"{a}-{z}: {m[w].sum() / c['m'][(c['r'] > a) & (c['r'] < z)].sum():.2f}, {av(d['fs'][w] > 250):.2f}, {av(d['fE'][w] * A0[f] / pull[w]):.3f}, {av(1 / (1 + (d['fs'][w] / 250) ** 8)):.3f} | "
            say(s)
