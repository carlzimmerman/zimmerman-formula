"""Same question, no code shared: each galaxy has its own shift and its own star weight. Then a look without any law."""
import math, os, pathlib
import numpy as np
root = pathlib.Path(os.environ.get('SPARC_DIR', pathlib.Path(__file__).resolve().parents[2] / 'closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc'))
U = 2.99792458e8 * 67.4 * math.sqrt(0.6847) / 3.0856775814913673e19 / 1e-10 / math.sqrt(8 * math.pi / 3)    # a0 = kappa U, in 1e-10 m/s^2
G = []
for line in (root / 'SPARC_Lelli2016c.mrt').read_text().splitlines():
    p = line.split()
    if len(p) < 18 or not (p[1].lstrip('-').isdigit() and p[4].isdigit() and p[17].isdigit()): continue
    f = root / 'rotmod' / (p[0] + '_rotmod.dat')
    if not f.exists() or p[17] == '3' or float(p[5]) < 30: continue
    a = np.array([[float(z) for z in l.split()[:6]] for l in f.read_text().splitlines() if l.strip() and l[0] != '#']); a = a[(a[:, 1] > 0) & (a[:, 2] < 0.1 * a[:, 1])]
    if len(a) == 0: continue
    k = 1e6 / (a[:, 0] * 3.0856775814913673e19) / 1e-10; far = 73 / 67.4 if p[4] == '1' else 1
    G.append((p[0], a[:, 1]**2 * k / far, a[:, 3] * abs(a[:, 3]) * k, a[:, 4]**2 * k, a[:, 5]**2 * k, 2 * a[:, 2] / a[:, 1] / math.log(10)))
def pull(n, d):
    """whole pull y (units a0) from ordinary pull n: halving on X in (d, 1) for X sqrt(X^2-d^2)/(1-X) = n"""
    lo, hi = np.full(n.shape, d), np.ones(n.shape)
    for _ in range(46):
        m = (lo + hi) / 2; big = m * np.sqrt(np.maximum(m * m - d * d, 0)) > n * (1 - m); hi = np.where(big, m, hi); lo = np.where(big, lo, m)
    return n / np.maximum((lo + hi) / 2, 1e-300)
grid = np.linspace(-0.25, 0.25, 13); ups = 0.5 * 10**grid; pri = (grid / 0.1)**2
def row(g, a0, d):
    _, t, gas, disc, bul, s = g; n = np.maximum(gas + np.outer(ups, disc) + 1.4 * np.outer(ups, bul), 1e-4) / a0
    r = np.log10(t) - np.log10(pull(n, d) * a0); w = 1 / (s**2 + 0.04**2); A, B, C = (r * r * w).sum(1), (r * w).sum(1), w.sum()
    x = A - B * B / (C + 100) + pri; b = x.min(); return b - 2 * math.log(np.exp(-(x - b) / 2).sum())      # shift of 0.10 dex per galaxy allowed
ds = np.array([0, .005, .01, .02, .03, .04, .05, .07, .1, .15, .2, .3, .5, .98]); ks = np.array([.35, .40, .45, .50, .55, .60, .70, .85, 1.1])
T = np.array([[[row(g, k * U, d) for d in ds] for k in ks] for g in G])
def prof(t): return t.min(0)
t = prof(T.sum(0)); i = int(t.argmin()); kapof = lambda d: math.sqrt(4 * math.pi / (-d - math.log(1 - d)))
print(len(G), 'galaxies,', sum(len(g[1]) for g in G), 'places')
print('known answer, d = 0 is form B:', f"{np.max(abs(pull(np.array([1e-3, .1, 1., 30.]), 0.) / np.array([(n / 2 + math.sqrt(n * n / 4 + n)) for n in (1e-3, .1, 1., 30.)]) - 1)):.0e}")
print('d : -2 ln L above the best (a0 free) :', '  '.join(f'{d:g}:{x - t.min():.0f}' for d, x in zip(ds, t)))
rng = np.random.default_rng(3); B = np.array([ds[prof(T[rng.integers(0, len(G), len(G))].sum(0)).argmin()] for _ in range(2000)])
j = next(j for j in range(i, len(ds)) if t[j] - t[i] > 9); e = float(np.interp(t[i] + 9, [t[j-1], t[j]], [ds[j-1], ds[j]])); q = float(np.quantile(B, 0.9987)); m = max(e, q)
print(f'best d {ds[i]:g} (kappa from a0 {ks[T.sum(0)[:, i].argmin()]:g}); 3 errors: d < {e:.3f}; 2000 redraws: middle {np.median(B):g}, 99.87 per cent below {q:g}; taking the larger, kappa > {kapof(m):.0f}')
print('\nwithout any law: share of ordinary matter in the whole pull at the last place of each galaxy')
for name, u in (('usual stars', 1.), ('stars twice as heavy', 2.)):
    sh = np.sort([(g[2][-1] + u * (0.5 * g[3][-1] + 0.7 * g[4][-1])) / g[1][-1] for g in G]); sh = sh[sh > 0]
    print(f'{name}: middle {np.median(sh):.2f}; below 0.98: {np.mean(sh < 0.98)*100:.0f} per cent of {len(sh)}; below 0.5: {(sh < .5).sum()}; below 0.2: {(sh < .2).sum()}; the tenth lowest {sh[9]:.3f}')
