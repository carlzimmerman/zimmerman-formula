"""Second look, no code shared: the waves summed one by one from their occupation numbers by integration, SPARC read from the public tables,
each galaxy with its own star weight, quality cuts of its own. python3 second.py"""
import math, os, pathlib
import numpy as np
from scipy import integrate, optimize
root = pathlib.Path(os.environ.get('SPARC_DIR', pathlib.Path(__file__).resolve().parents[2] / 'closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc'))
def number(gap):   # integral of p^2/(exp(p^2 + gap) - 1), with p = t/(1-t)
    f = lambda t: (lambda p: p * p / math.expm1(p * p + gap) / (1 - t)**2 if 0 < p * p + gap < 600 else 0.)(t / (1 - t)); return integrate.quad(f, 0, 1, limit=400, points=[min(.5, math.sqrt(gap) / (1 + math.sqrt(gap)))] if gap else None)[0]
N0 = number(0.); H = np.logspace(-7, 2.5, 160); X = np.array([(N0 - number(h) + 2 * (N0 - number(2 * h))) / (3 * N0) for h in H])
i = np.searchsorted(H, 1e-5); print(f'slope of the lean at weak pulls {np.polyfit(np.log(H[:i]), np.log(X[:i]), 1)[0]:.4f}; factor {X[i] / math.sqrt(H[i]):.4f}')
k = X[8] / math.sqrt(H[8]); lx = lambda h: np.where(h < H[0], k * np.sqrt(h), np.interp(np.log(np.clip(h, H[0], H[-1])), np.log(H), X))
waves = lambda u, c: u + c * lx(u / (c * k)**2); formb = lambda u, c: u + (np.sqrt(u * u + 4 * u) - u) / 2
gal = []
for l in (root / 'SPARC_Lelli2016c.mrt').read_text().splitlines():
    p = l.split()
    if len(p) < 18 or not (p[1].lstrip('-').isdigit() and p[17].isdigit()): continue
    f = root / 'rotmod' / (p[0] + '_rotmod.dat')
    if not f.exists() or p[17] == '3' or float(p[5]) < 30: continue
    a = np.array([[float(z) for z in x.split()[:6]] for x in f.read_text().splitlines() if x.strip() and x[0] != '#']); a = a[(a[:, 1] > 0) & (a[:, 2] < .1 * a[:, 1])]
    if len(a) >= 5: gal.append(a)
print(len(gal), 'galaxies,', sum(map(len, gal)), 'places')
def score(law, c, a0):
    tot = []
    for a in gal:
        r, v, e, vg, vd, vb = a.T; go = v * v * 1e6 / (r * 3.0857e19); eg = np.hypot(2 * e / v / math.log(10), .03)
        def chi(m, full=False):
            gb = (vg * abs(vg) + 10**m * (.5 * vd**2 + .7 * vb**2)) * 1e6 / (r * 3.0857e19); gb = np.clip(gb, 1e-15, None); d = np.log10(go / a0 / law(gb / a0, c)); return d if full else ((d / eg)**2).sum() + (m / .1)**2
        m = optimize.minimize_scalar(chi, bounds=(-.6, .6), method='bounded').x; tot.append((chi(m), np.sum(chi(m, True)**2), len(r)))
    t = np.array(tot); return t[:, 0], math.sqrt(t[:, 1].sum() / t[:, 2].sum())
rng = np.random.default_rng(7)
for name, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    b = score(formb, 1, a0); cs = [.5, .7, .85, 1., 1.2, 1.5, 2., 3.]; w = [score(waves, c, a0) for c in cs]; tot = np.array([x[0] for x in w]); i = int(tot.sum(1).argmin()); d = tot[i] - b[0]
    bs = np.array([d[rng.integers(0, len(gal), len(gal))].sum() for _ in range(4000)])
    print(f'{name}: form B chi2 {b[0].sum():.0f}, scatter {b[1]:.4f} dex | waves by c: ' + ', '.join(f'{c:g}: {t.sum():.0f} ({x[1]:.4f})' for c, t, x in zip(cs, tot, w)) + f' | best c = {cs[i]:g}, chi2 minus form B {d.sum():+.0f} +- {bs.std():.0f} (galaxies drawn again)')
