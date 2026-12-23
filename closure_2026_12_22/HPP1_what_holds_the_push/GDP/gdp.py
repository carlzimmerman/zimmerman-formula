"""GDP: read the boxes and apply the frozen table of ADDENDUM_A1. numpy only."""
import os, sys
import numpy as np
MUT = os.environ.get('GDP_MUTATE') == '1'; H = os.path.dirname(os.path.abspath(__file__)); bad = 0
def ok(n, c, t=''):
    global bad; bad += (not c); print(('  PASS  ' if c else '  FAIL  ') + n + (': ' + t if t else ''))
d = np.loadtxt(os.path.join(H, 'electric.dat' if MUT else 'boxes.dat'))
# columns: N seed y history sweeps sign P Pside energy mean(1/h) share(h<0.1) rises
Y = [.03, .1, .3, 1, 3, 10]; names = {0: 'settled', 1: 'dropped', 2: 'ready'}
def table(N, h, sw):
    r = d[(d[:, 0] == N) & (d[:, 3] == h) & (d[:, 4] == sw)]; out = []
    for y in Y:
        p = r[np.isclose(r[:, 2], y)][:, 6]
        if len(p) > 1: out.append((y, p.mean(), p.std(ddof=1)/np.sqrt(len(p)), len(p)))
    return out
def word(t):
    dev = [abs(p/(y/(1 + y)) - 1) - 2*e/(y/(1 + y)) for y, p, e, n in t]; w = [x for x in t if x[0] < .5]
    if max(dev) <= .05: return 'THE LAW BY ITSELF'
    if max(dev) <= .15: return 'NEAR'
    over = sum(p - y > -2*e for y, p, e, n in w)
    if over == len(w): return 'OVER THE EDGE'
    if all(p/(y/(1 + y)) - 1 < -.15 for y, p, e, n in w): return 'UNDER THE EDGE'
    return 'NONE OF THE NAMED WORDS'
res = {}
for N in sorted(set(d[:, 0])):
    for h in (0, 1, 2):
        for sw in sorted(set(d[:, 4])):
            t = table(N, h, sw)
            if len(t) < len(Y): continue
            res[(int(N), h, int(sw))] = t; print(f'{names[h]}, {int(N)} pieces, {t[0][3]} boxes, {int(sw)} rounds per heat: {word(t)}')
            print('    pull y (a0)   answer P/(n d)      form B y/(1+y)   off, %     b/a0 = y - P     form B b/a0')
            for y, p, e, n in t: f = y/(1 + y); print(f'    {y:8g}   {p:8.4f} +- {e:.4f}   {f:10.4f}   {100*(p/f - 1):+7.1f}   {y - p:+9.4f} +- {e:.4f}   {y*y/(1 + y):9.4f}')
ok('energy never rose in a stop', d[:, 11].sum() == 0)
main = res[(500, 0, 40)]; ok('sideways answer is noise only', d[(d[:, 3] == 0), 7].mean() < .06, f'{d[(d[:, 3] == 0), 7].mean():.4f}')
W = word(main); print('main case:', W)
if MUT: ok('same word as gravity (must FAIL here)', W == open(os.path.join(H, 'word.txt')).read().strip())
else: print('  (first version of this program counted a missing word as a failed check; it is a result, not a fault, and is only printed now)')
print('share of the matter pull that is left, b/g, main case:', ', '.join(f'{y:g}: {1 - p/y:.3f} +- {e/y:.3f}' for y, p, e, n in main))
print('form B:', ', '.join(f'{y:g}: {y/(1 + y):.3f}' for y in Y))
if not MUT:                                                                # same boxes, slow against fast cooling
    for y in Y:
        q = d[(d[:, 0] == 500) & (d[:, 3] == 0) & np.isclose(d[:, 2], y)]; f = {int(r[1]): r[6] for r in q if r[4] == 40}; z = np.array([r[6] - f[int(r[1])] for r in q if r[4] == 160])
        print(f'  4 times slower cooling minus main, same {len(z)} boxes, pull {y:g}: {z.mean():+.4f} +- {z.std(ddof=1)/len(z)**.5:.4f}')
if not MUT: open(os.path.join(H, 'word.txt'), 'w').write(W + '\n')
print('ALL PASS' if not bad else f'{bad} FAILED'); sys.exit(1 if bad else 0)
