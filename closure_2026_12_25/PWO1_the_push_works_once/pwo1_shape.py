"""PWO1, beside, no vote, written after the canonical count: could some other supply have saved a dial value? A supply moves all radii up or down nearly together; it cannot mend a shape. For each dial value: how many of the twelve histories could lie within 0.10 dex of the law
at all eleven radii if each were shifted by its own best amount (half of highest less lowest miss at most 0.10). python3 -B pwo1_shape.py -> pwo1_shape.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import numpy as np, pwo1_gal as g, pwo1_grade1 as g1
D = {k: g.num(v) for k, v in g.done().items()}; OUT = []; say = lambda x='': (print(x), OUT.append(x)); say('PWO1, beside: histories of twelve whose SHAPE could fit the law if the supply were free (each shifted by its own best amount), and that shift, dex, middle at supply 20 and 60')
for f in g.A0:
    for s, mode in ((1., 0), (.7, 0), (.5, 0), (1., 6)):
        for d in g1.dials():
            row = []
            for M in g.MM:
                x = [D.get(g.key(g.J(f, M, i, g1.at(d, i), s=s, mode=mode))) for i in range(12)]
                if any(v is None for v in x): row.append('%.0e -' % M); continue
                a = np.array([v['lm'] for v in x]); h = (a.max(1) - a.min(1)) / 2; m = (a.max(1) + a.min(1)) / 2; row.append('%.0e %2d (%d, %d) %+.2f %+.2f' % (M, (h <= .1).sum(), (h[:6] <= .1).sum(), (h[6:] <= .1).sum(), -np.median(m[:6]), -np.median(m[6:])))
            if any('(' in r for r in row): say('  %-9s %s %-28s %s' % (f, 'by decree ' if mode else 'push %-4g ' % s, g1.name(d), ' | '.join(row)))
say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_shape.out', 'w').write('\n'.join(OUT) + '\n')
