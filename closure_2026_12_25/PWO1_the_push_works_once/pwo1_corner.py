"""PWO1, beside, no vote, after the second program had reported (DEPARTURES.md, D21): a weaker push that ends late, a corner the page does not run. python3 -B pwo1_corner.py run FOOT WORKERS; python3 -B pwo1_corner.py read
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import sys, numpy as np
import pwo1_gal as g, pwo1_grade1 as g1
S = (.5, .4, .3); W = (('each galaxy, about 3 after it has gathered', lambda i: g.GD[3][i % 3]), ('one time for all, 10', lambda i: 10.))
if sys.argv[1] == 'run': g.run([g.J(sys.argv[2], M, i, T, s=s) for s in S for M in g.MM for i in range(12) for T in sorted({p(i) for _, p in W})], int(sys.argv[3])); print('done')
else:
    OUT = []; say = lambda x='': (print(x), OUT.append(x)); say('PWO1, beside, no vote, after the fact: a weaker push that ends late. On the law (0.10 dex at eleven radii), of 6 with supply 20 and of 6 with supply 60, at 1e9, 1e10, 1e11, 3e11 Msun | middle of the worst miss with supply 20, dex, and in brackets the middle miss at R/2 and R')
    for f in g.A0:
        for s in (1.,) + S:
            for n, p in W:
                a, b = [], []
                for M in g.MM:
                    x = [np.array(g1.get(f, M, i, p(i), s=s)['lm']) for i in range(12)]; ok = [abs(l).max() <= .1 for l in x]; a.append('%d+%d' % (sum(ok[:6]), sum(ok[6:]))); m = np.median(x[:6], 0); b.append('%.2f (%+.2f %+.2f)' % (np.median([abs(l).max() for l in x[:6]]), m[-2], m[-1]))
                say('  %-9s push %.1f of a0, %-43s %s | %s' % (f, s, n, ' '.join(a), ' '.join(b)))
    say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_corner.out', 'w').write('\n'.join(OUT) + '\n')
