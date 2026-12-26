"""PWO1, test 1: the grade (FROZEN_CRITERIA.md section 3.1). python3 -B pwo1_grade1.py -> pwo1_grade1.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, sys, numpy as np
import pwo1_gal as g
D = {k: g.num(v) for k, v in g.done().items()}; OUT = []
def say(x=''): print(x); OUT.append(x)
get = lambda f, M, i, T, **o: D.get(g.key(g.J(f, M, i, T, **o)))
def dials(): return [('T', t) for t in g.TT] + [('G', d) for d in (0, 1, 3)]
at = lambda d, i: g.GD[d[1]][i % 3] if d[0] == 'G' else d[1]
name = lambda d: 'one time, %.4g Gyr' % d[1] if d[0] == 'T' else 'each galaxy, delay %s' % {0: '0', 1: '1', 3: 'about 3'}[d[1]]
def look(f, d, MM=g.MM, H=range(12), **o):
    q = {M: [get(f, M, i, at(d, i), **o) for i in H] for M in MM}; return q if all(x is not None for v in q.values() for x in v) else None
on = lambda v: [abs(np.array(x['lm'])).max() <= .1 for x in v]
def count(q): return {M: (sum(on(v)), sum(on(v[:6])), sum(on(v[6:]))) for M, v in q.items()}
passes = lambda c: all(x[0] >= 10 for x in c.values()); supply20 = lambda c: all(x[1] >= 5 for x in c.values()); supplyM = lambda c: all(max(x[1:]) >= 5 for x in c.values())
mid = lambda v, k: float(np.median([x['lm'][k] for x in v])); energy = lambda v: float(np.median([x['push'] / x['need'] for x in v if x['need'] > 0]))
def best(f, **o):
    r = [(sum(x[0] for x in count(q).values()), -np.mean([abs(np.array(x['lm'])).max() for v in q.values() for x in v]), d) for d in dials() for q in [look(f, d, **o)] if q]; return max(r, key=lambda z: z[:2])[2] if r else None
def table(f, s=1.):
    ok = False
    for d in dials():
        q = look(f, d, s=s)
        if not q: continue
        c = count(q); say('  %-28s on the law, of 12 (supply 20, supply 60): %s | all %s, supply 20 %s, supply by mass %s' % (name(d), '; '.join('%.0e %d (%d, %d)' % (M, *c[M]) for M in g.MM), *('PASS' if p(c) else 'no' for p in (passes, supply20, supplyM)))); ok = True
        for M in g.MM: v = q[M]; say('      %.0e: push over need %.2f; middle miss, dex, at 2 kpc, R/8, R/4, R/2, R: supply 20 %s | supply 60 %s | spread over the twelve inside %.3f' % (M, energy(v), *(' '.join('%+.3f' % float(np.median([np.interp(np.log(r), np.log(x['r']), x['lm']) for x in w for r in [rr(x)]])) for rr in (lambda x: 2., lambda x: x['R'] / 8, lambda x: x['R'] / 4, lambda x: x['R'] / 2, lambda x: x['R'])) for w in (v[:6], v[6:])), float(np.mean([np.std([x['lm'][k] for x in v]) for k in range(10)]))))
    return ok
if __name__ == '__main__':
    say('PWO1, test 1: round galaxies. On the law: within 0.10 dex at ten radii from 2 kpc to R/2 and at R, mean of the last billion years')
    for f in ('canonical', 'alt'):
        for s in (1., .7, .5):
            if any(k.startswith(f + '|') and '|s%g|' % s in k for k in D): say('\n%s, strength of the push %g of a0' % (f, s)); table(f, s)
        b = best(f)
        if b: say('  best dial value of %s: %s' % (f, name(b)))
    say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_grade1.out', 'w').write('\n'.join(OUT) + '\n')
