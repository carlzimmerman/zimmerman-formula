"""The same question asked another way, no code shared: every galaxy may be off as a whole (distance, tilt, star weight),
so only the shape inside each galaxy and the scatter between galaxies speak. Profile over alpha, galaxies left out in tenths."""
import math, os, pathlib
import numpy as np
root = pathlib.Path(os.environ.get('SPARC_DIR', pathlib.Path(__file__).resolve().parents[2] / 'closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc'))
Hv = 67.4 * math.sqrt(0.6847) / 3.0856775814913673e19             # 1/s
scale = 299792458.0 * Hv / 1e-10                                   # c H of the vacuum alone, in 1e-10 m/s^2
info = {}
for line in (root / 'SPARC_Lelli2016c.mrt').read_text().splitlines():
    p = line.split()
    if len(p) >= 18 and p[1].lstrip('-').isdigit() and p[4].isdigit() and p[17].isdigit(): info[p[0]] = p
G = []
for name, p in info.items():
    f = root / 'rotmod' / (name + '_rotmod.dat')
    if not f.exists() or int(p[17]) == 3 or float(p[5]) < 30: continue
    a = np.array([[float(z) for z in l.split()[:6]] for l in f.read_text().splitlines() if l.strip() and l[0] != '#'])
    a = a[(a[:, 1] > 0) & (a[:, 2] < 0.1 * a[:, 1])]
    if len(a) == 0: continue
    k = 1e6 / (a[:, 0] * 3.0856775814913673e19) / 1e-10
    far = 73 / 67.4 if p[4] == '1' else 1
    G.append(dict(y=np.log10(a[:, 1]**2 * k / far), gas=a[:, 3] * abs(a[:, 3]) * k, disc=a[:, 4]**2 * k, bul=a[:, 5]**2 * k,
                  s=2 * a[:, 2] / a[:, 1] / math.log(10)))
def pull(gn, a0, al):                                              # solved for the whole pull by iteration-free root of x^2 + al gn x - a0 gn
    return gn + 2 * a0 * gn / (al * gn + np.sqrt(al * al * gn * gn + 4 * a0 * gn))
def chi(g, a0, al, u, w, own=0.10, floor=0.04):
    gn = np.maximum(g['gas'] + u * g['disc'] + w * g['bul'], 1e-4); r = g['y'] - np.log10(pull(gn, a0, al)); v = g['s']**2 + floor**2
    a, b, c = np.sum(r * r / v), np.sum(r / v), np.sum(1 / v)
    return a - b * b / (c + 1 / own**2)                            # one free shift per galaxy, 0.10 dex allowed
ups = 0.5 * 10**np.linspace(-0.25, 0.25, 21)                       # star weight of each galaxy's own disc, 0.1 dex allowed; bulge 1.4 times it
pri = (np.linspace(-0.25, 0.25, 21) / 0.1)**2
def table(a0, als):
    return np.array([[-2 * np.log(np.sum(np.exp(-0.5 * (np.array([chi(g, a0, al, u, 1.4 * u) for u in ups]) + pri - base[i])))) + base[i]
                      for al in als] for i, g in enumerate(G)])
base = np.array([chi(g, scale / 6, 1.0, 0.5, 0.7) for g in G])
als = np.array([0, 1/3, 0.5, 0.67, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5, 1.8, 2.2])
def best(t):
    i = int(np.clip(np.argmin(t), 1, len(als) - 2)); c = np.polyfit(als[i-1:i+2], t[i-1:i+2], 2); return -c[1] / (2 * c[0])
print(len(G), 'galaxies,', sum(len(g['y']) for g in G), 'places; c H of the vacuum', round(scale, 3), 'e-10 m/s^2')
rng = np.random.default_rng(7)
for name, a0 in (('a0 = cH/6 (kappa 0.482)', scale / 6), ('kappa 1/2', scale / 2.8944050 / 2)):
    T = table(a0, als); t = T.sum(0); W = [best(T[rng.integers(0, len(G), len(G))].sum(0)) for _ in range(2000)]
    print(name, '| -2 ln L against the best:', ' '.join(f'{a:.2f}:{x - t.min():.0f}' for a, x in zip(als, t)))
    print('   alpha', round(best(t), 2), '+-', round(float(np.std(W)), 2), '; share of 2000 redraws at 1/3 or below:', np.mean(np.array(W) <= 1/3))
print('one scale and the counting kept: a0 = cH/2 (kappa 1.447), alpha 1, against cH/6, alpha 1: worse by',
      round(float((table(scale / 2, np.array([1.0])) - table(scale / 6, np.array([1.0]))).sum())))
