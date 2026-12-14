"""REDTEAM_MASS1 (criteria 7c7b2c1e1c). Prints every number it decides on."""
import json, math, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(H, '..', '..', '..', '..')
d = json.load(open(os.path.join(H, '..', '..', 'click', 'data_mmr1.json')))
A = {}
for l in open(os.path.join(ROOT, 'real_research', 'data', 'slacs_auger2009_lenses.tsv')):
    c = l.rstrip('\n').split('\t')
    if len(c) > 26 and c[1].strip().startswith('J'):
        try: A[c[1].strip()] = (float(c[23]), float(c[25]))
        except ValueError: pass
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)
def shifted(r, fac=1.0, bias=0.0):
    y2 = r['yN'] * fac
    return math.log10(r['R'] * nu(r['yN']) / (nu(y2) * fac) / (1 - bias))
def mean_se(v, s):
    w = 1 / (np.array(s) ** 2 + 0.01); m = float(np.sum(w * v) / np.sum(w)); return m, float(1 / math.sqrt(np.sum(w)))
def word(m0, m1, se):
    return 'ABSORBED' if abs(m1) <= 2 * se else 'PARTLY' if abs(m1) <= 0.5 * abs(m0) else 'SURVIVES'
words = {}
for f in ['canonical', 'alt']:
    S = [r for r in d[f] if r['set'] == 'SLACS']; X = [r for r in d[f] if r['set'] == 'X-COP']
    ctrl = max(abs(shifted(r) - math.log10(r['R'])) for r in S + X)
    miss = [r['name'] for r in S if r['name'] not in A]
    chab = max(abs(math.log10(r['Mb_tot']) - A[r['name']][0]) for r in S if r['name'] in A)
    print(f'{f}: control max |dlogR| {ctrl:.2e}; SLACS rows {len(S)}, Auger-matched {len(S) - len(miss)}; max |logMb - logM_Chab| {chab:.3f}')
    s0 = [math.log10(r['R']) for r in S]; ss = [r['sig'] for r in S]
    s1 = [shifted(r, 10 ** (A[r['name']][1] - A[r['name']][0])) if r['name'] in A else math.log10(r['R']) for r in S]
    m0, se = mean_se(np.array(s0), ss); m1, _ = mean_se(np.array(s1), ss)
    w = word(m0, m1, se); words.setdefault('SLACS Salpeter', []).append(w)
    print(f'  SLACS   Chabrier {m0:+.3f}  Salpeter {m1:+.3f}  (se {se:.3f})  -> {w}')
    x0 = [math.log10(r['R']) for r in X]; xs = [r['sig'] for r in X]; m0, se = mean_se(np.array(x0), xs)
    for lab, fac, b in [('stars x2', 1.15, 0.0), ('bias 0.1', 1.0, 0.1), ('bias 0.2', 1.0, 0.2), ('stars x2 + bias 0.1', 1.15, 0.1)]:
        m1, _ = mean_se(np.array([shifted(r, fac, b) for r in X]), xs); w = word(m0, m1, se); words.setdefault('X-COP ' + lab, []).append(w)
        print(f'  X-COP   base {m0:+.3f}  {lab:20s} {m1:+.3f}  (se {se:.3f})  -> {w}')
print('WORDS (both footings must agree):')
for k, v in words.items(): print(f'  {k:26s} {v[0] if v[0] == v[1] else "SPLIT " + str(v)}')
print('kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
