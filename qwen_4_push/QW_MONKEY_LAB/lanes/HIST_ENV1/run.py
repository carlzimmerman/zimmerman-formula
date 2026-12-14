"""HIST_ENV1 (criteria 9ae07d84b7). Reads local raw tables; prints every number it decides on."""
import json, math, os, re
import numpy as np
from scipy.stats import spearmanr
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(H, '..', '..', '..', '..')
RAW = os.path.join(ROOT, 'real_research', 'data', 'history_env_2026_12_14')
d = json.load(open(os.path.join(H, '..', '..', 'click', 'data_mmr1.json')))
K0 = {}
for l in open(os.path.join(RAW, 'xcop_K0.tsv')).read().splitlines()[1:]:
    n, v = l.split('\t'); K0[n.strip()] = float(re.match(r'\s*([0-9.]+)', v).group(1))
ENV = {}
for l in open(os.path.join(RAW, 'slacs_env_treu2009.tsv')).read().splitlines()[1:]:
    n, a, b = l.split('\t'); ENV[n] = math.log10(float(a) / float(b))
rng = np.random.default_rng(20261214)
def perm_p(x, y, stat, n=20000):
    s0 = stat(x, y); c = sum(abs(stat(rng.permutation(x), y)) >= abs(s0) for _ in range(n)); return s0, (c + 1) / (n + 1)
rho = lambda x, y: spearmanr(x, y)[0]
diff = lambda x, y: y[x == 1].mean() - y[x == 0].mean()
def table():
    res = {}
    for f in ['canonical', 'alt']:
        rows = d[f]
        X = [(math.log10(K0[r['name']]), math.log10(r['R'])) for r in rows if r['set'] == 'X-COP']
        S = [(ENV[r['name']], math.log10(r['R'])) for r in rows if r['set'] == 'SLACS' and r['name'] in ENV]
        xk, yx = np.array(X).T; xs, ys = np.array(S).T
        res[f] = dict(xcop_K0=perm_p(xk, yx, rho), xcop_CC=perm_p((xk < math.log10(30)).astype(int), yx, diff),
                      slacs_env=perm_p(xs, ys, rho), n=(len(X), len(S)), data=(xk, yx, xs, ys))
    return res
def word(r, test):
    (s1, p1), (s2, p2) = r['canonical'][test], r['alt'][test]
    same = np.sign(s1) == np.sign(s2)
    return 'TRACKS' if same and p1 < 0.01 and p2 < 0.01 else 'HINT' if same and p1 < 0.05 and p2 < 0.05 else 'NO SIGNAL'
R = table()
for f in ['canonical', 'alt']:
    print(f"{f}: n X-COP {R[f]['n'][0]}, SLACS {R[f]['n'][1]}")
    for t in ['xcop_K0', 'xcop_CC', 'slacs_env']: print(f"  {t:10s} stat {R[f][t][0]:+.3f}  p {R[f][t][1]:.4f}")
for t in ['xcop_K0', 'xcop_CC', 'slacs_env']: print(f'WORD {t}: {word(R, t)}')
# twins
xk, yx, xs, ys = R['canonical']['data']
z = lambda v: (v - v.mean()) / v.std()
_, pa = perm_p(xs, ys + 0.3 * z(xs), rho, 2000); _, pb = perm_p(xk, yx + 0.3 * z(xk), rho, 2000)
print(f'twin a (injected 0.3 dex/sd): SLACS p {pa:.4f}, X-COP p {pb:.4f} -> bites: {pa < 0.01 and pb < 0.01}')
fp = sum(perm_p(rng.permutation(xs), ys, rho, 400)[1] < 0.01 for _ in range(100))
print(f'twin b (shuffled variable, SLACS): {fp}/100 false TRACKS-level p -> bites: {fp <= 5}')
print('kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
