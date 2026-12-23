"""GWP4B known answers. python3 known.py -> known.out ; exit 1 when the sabotage is caught and all else passes, 2 otherwise"""
import sys
from model import *
from score import hist, word, name
out = open(os.path.join(HERE, 'known.out'), 'w'); bad = 0
def say(x): print(x); out.write(x + '\n')
def ck(ok, x): global bad; bad += not ok; say(('PASS ' if ok else 'FAIL ') + x)
k = lambda fn, f=1.: (lambda d: np.log((d['K'] * f / Klaw(d['b'] * f)).mean(0)))(np.load(fn))
for f in A0:
    for q in KIND:
        r = A0['canonical'] / A0[f]; a, b = k(name('f', q, f, .4, 'tiny')), k(name('f', q, 'canonical', .4, 'ctrl'), r); ck(abs(a[1] - b[1]) <= .02, f'switch 0.001 against no push, no loss, {f} {q}, 20,000 shells: ln K/K_law at 100 kpc {a[1]:.4f} for {b[1]:.4f} (0.02 allowed)')
        a, b = np.load(name('c', q, f, .4, 'huge')), np.load(name('c', q, f, .4, 'hugeold')); g = max(np.abs(a[i] / b[i] - 1).max() for i in 'Kb'); ck(g <= 1e-9, f'switch 1e7, calm charge only against all charge, {f} {q}, fast build, 8,000 shells: largest relative gap {g:.1e}')
# M by finite differences of the page's own F, and its bound
F = lambda q: 1 / (1 + q ** 4); h = 1e-4; q = np.linspace(.01, 3, 200001); Fp = lambda q: (F(q + h) - F(q - h)) / 2 / h; S = (((q + h) * Fp(q + h)) - ((q - h) * Fp(q - h))) / 2 / h; A = -16 * q ** 3 * (1 - q ** 4) / (1 + q ** 4) ** 3
ck(np.abs(S - A).max() < 1e-5, f'd(qF\')/dq by differences against the formula in the programs: largest gap {np.abs(S - A).max():.1e}; M > 0 everywhere needs y < {-1.5 / S.min():.4f} s_c^2, worst at q = {q[S.argmin()]:.3f} s_c^2 (s = {q[S.argmin()] ** .5:.3f} s_c)')
band = lambda y: q[1 + 2 / 3 * y * A <= 0] ** .5
for y in (1., 3., 10., 30.): b = band(y); say(f'    y = {y:g} s_c^2: M <= 0 for s from {b.min():.2f} to {b.max():.2f} s_c')
sab = True
for f in A0: c = hist('c', 'own10', f); w = word(c); sab &= len(c) == 3 and w != 'FITS'; say(f'sabotage, ten times the switch, {f}: {w}, C at 100 kpc ' + ' / '.join(f'{a[0]:+.2f}' for a, _ in c.values()))
say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('caught' if sab else 'NOT CAUGHT')); out.close(); sys.exit(1 if sab and not bad else 2)
