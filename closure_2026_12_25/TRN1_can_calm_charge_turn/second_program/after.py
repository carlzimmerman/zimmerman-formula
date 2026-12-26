"""TRN1B after.py: made after the numbers of drives.py; no vote. Checks of the slope with planted answers, and how far the gas is from being able to pay."""
import json, os
import numpy as np
from flat import round_g, lawg, A, G, EPS
from drives import slope, word
H = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(H+'/drives.json'))
for f in A:
    R = [r for r in D['as in the rules'] if r['foot'] == f]; print('==', f)
    for s in (-.045, -.02): print('  planted slope %.3f (and a run with mass): read %.4f, %s' % (s, slope([dict(M=r['M'], q=r['q'], D={'p': s*np.log10(r['q'])+.03*(np.log10(r['M'])-10)}) for r in R], 'p'), word(s)))
    def lost(r, b): g = r['x']*A[f]; x = r['x']; gN = g-A[f]*(x/(1+x)+EPS*x); return .5*np.log10(round_g(gN, b, A[f])/lawg(gN, A[f]))
    print('  planted b from 0.15 (gas/stars 0.1) to 0.35 (10), even in the log: slope %.4f (the task says about -0.045)' % slope([dict(M=r['M'], q=r['q'], D={'p': lost(r, .25+.1*np.log10(r['q']))}) for r in R], 'p'))
    print('  the task\'s round formula by itself: b 0.05, 0.1, 0.2, 0.35 at pull 0.2 a0: ', ' '.join('%.4f' % lost(dict(x=.2), b) for b in (.05, .1, .2, .35)))
    for t in (-.011, -.030):
        for inh in (0, 1):
            lo, hi = 0, 200
            for _ in range(50): m = .5*(lo+hi); lo, hi = (m, hi) if slope([dict(M=r['M'], q=r['q'], D={'p': lost(r, min(m*r['brake']*2+inh*r['inh'], .95))}) for r in R], 'p') > t else (lo, m)
            print('  slope %.3f needs the gas at the edge to give ALL its turning %.1f times over (%s inherited part)' % (t, m, 'with' if inh else 'without'))
    print('  gas over calm charge in the ring zone: poor %.3f, rich %.3f' % tuple(np.mean([r['Mg']/r['Mc'] for r in R if c(r['q'])]) for c in (lambda q: q < .2, lambda q: q > 9)))
    print('  drives without limit, brake only: slope against how many times over the gas gives ALL its turning; without | with inherited part | inherited in step')
    for m in (.5, 1, 2.5, 5):
        s = [slope([dict(M=r['M'], q=r['q'], D={'p': lost(r, min(2*m*r['brake']+(i > 0)*r['inh']*((r['q']/(1+r['q'])/.5)**.4 if i == 2 else 1), .95))}) for r in R], 'p') for i in (0, 1, 2)]; print('    %.1f: %.4f | %.4f %s | %.4f %s;  b of the rich discs %.2f' % (m, s[0], s[1], word(s[1]), s[2], word(s[2]), np.mean([2*m*r['brake']+r['inh'] for r in R if r['q'] > 9])))
    i = [r['L'] if 'L' in r else r['RL'] for r in R]; print('  gas that gives half its turning in 2.5 billion years must drift inward at (km/s), M 1e9, 1e10, 1e11, gas-rich:', ' '.join('%.1f' % (.5*r['RL']/2.5/1.0227) for r in R if r['q'] > 9 and r['M'] in (1e9, 1e10, 1e11)))
