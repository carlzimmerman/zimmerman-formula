"""K20: is (d, p) = (3, 2) the only pair of whole numbers, of any size, whose law gives kappa = 1/2? Numbers beside the Lean proof.
Criteria: FROZEN_CRITERIA_K20.md (committed alone first). Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED.
The law is f(A) ~ exp(-lambda |A|^p) in d dimensions; kappa = sqrt(8 pi/3)/(2 pi) * rms/mean. KAPPA20_MUTATE=1 puts the third moment where the second belongs."""
import os, sys, math, json
import numpy as np
from scipy.special import gammaln
from scipy.integrate import quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get('KAPPA20_MUTATE') == '1'
SECOND = 3 if MUT else 2                                   # the moment put in the place of the second
TARGET = 3 * math.pi / 8
bad = []
def chk(name, ok, said):
    print(('  [PASS] ' if ok else '  [FAIL] ') + name + '\n         ' + said)
    if not ok: bad.append(name.split()[0])
def lnR(d, p):                                             # ln of <A^2> / <|A|>^2 from Gamma values
    return gammaln((d + 2) / p) + gammaln(d / p) - 2 * gammaln((d + 1) / p)
def kappa(d, p): return np.sqrt(2 / (3 * math.pi)) * np.exp(0.5 * lnR(d, p))
def moment(d, p, n):                                       # the integral itself, lambda = 1
    f = lambda x: x ** (d - 1 + n) * math.exp(-x ** p)
    top = 1.0
    while top ** p < 60 + 3 * (d + n) * max(1.0, math.log(top + 1)): top *= 1.3
    cut = sorted({min(1.0, top / 2), min(((d + n) / p) ** (1 / p), top * 0.9)})
    return quad(f, 0, top, points=cut, limit=400, epsabs=0, epsrel=1e-13)[0]
print('K20 ' + ('MUTATE' if MUT else 'normal') + '. kappa = 1/2 FITTED in the frozen action; footings never pooled.')
PAIRS = [(1, 1), (2, 4), (3, 2), (6, 1), (4, 2), (2.5, 3.3), (3, 1.7), (7.2, 0.9), (1.4, 5.5), (12, 6)]
w = 0.0
for d, p in PAIRS:
    r = moment(d, p, SECOND) * moment(d, p, 0) / moment(d, p, 1) ** 2
    w = max(w, abs(r / math.exp(lnR(d, p)) - 1))
chk('Q1 the integrals agree with the Gamma expression', w < 1e-10, f'ten pairs, largest relative difference {w:.1e} (line 1e-10)')
w2, below = 0.0, True
for d, p in PAIRS:
    s = d + 1 + p * np.arange(200000.0)
    q = math.exp(-np.sum(np.log1p(-1 / s ** 2))); r = math.exp(lnR(d, p))
    w2 = max(w2, abs(q / r - 1)); below &= q < r
chk('Q2 the product of s^2/(s^2 - 1), s = d + 1 + m p, tends to it from below', w2 < 1e-5 and below, f'200,000 factors, largest relative gap {w2:.1e} (line 1e-5), all from below: {below}')
rng = np.random.default_rng(20)
d = np.exp(rng.uniform(math.log(.2), math.log(40), 2000)); p = np.exp(rng.uniform(math.log(.2), math.log(40), 2000)); up = 1 + rng.uniform(.001, 1, 2000)
f = (lambda a, b: lnR(a, b)) if not MUT else (lambda a, b: gammaln((a + 3) / b) + gammaln(a / b) - 2 * gammaln((a + 1) / b))
g1, g2 = f(d, p) - f(d * up, p), f(d, p) - f(d, p * up)
chk('Q3 it falls strictly in d and in p', g1.min() > 0 and g2.min() > 0, f'2,000 pairs of real numbers from 0.2 to 40: smallest fall of ln R {g1.min():.1e} (d), {g2.min():.1e} (p)')
D, Q = np.meshgrid(np.arange(1, 201.), np.arange(1, 201.), indexing='ij')
K = np.sqrt(2 / (3 * math.pi)) * np.exp(0.5 * f(D, Q)); off = np.abs(K - 0.5)
hit = [(int(D[i]), int(Q[i])) for i in zip(*np.where(off < 1e-9))]
order = np.argsort(off, axis=None)[:9]; near = [(int(D.flat[i]), int(Q.flat[i]), float(K.flat[i])) for i in order]
chk('Q4 over whole d, p from 1 to 200 only (3, 2) gives 1/2', hit == [(3, 2)], 'hits ' + str(hit) + '; nearest: ' + ', '.join(f'({a}, {b}) {k:.6f}' for a, b, k in near))
try:
    p2 = brentq(lambda q: kappa(2, q) - .5, 4, 5); p4 = brentq(lambda q: kappa(4, q) - .5, 1, 2); ok = abs(kappa(3, 2) - .5) < 1e-15
except ValueError: p2 = p4 = float('nan'); ok = False
chk('Q5 with real numbers 1/2 lies on a curve', ok, f'(2, {p2:.4f}), (3, 2), (4, {p4:.4f})')
json.dump(dict(mutate=MUT, failed=bad, nearest=near, curve=[p2, p4], q1=w, q2=w2), open(os.path.join(HERE, 'kappa20_results' + ('_MUTATE' if MUT else '') + '.json'), 'w'), indent=1)
print(f'\n{5 - len(bad)}/5 PASS' + ('' if not bad else '; failed: ' + ' '.join(bad)))
sys.exit(1 if bad else 0)
