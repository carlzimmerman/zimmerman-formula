"""PWO1: the tables of the result page, from the runs on file. No new line, no vote. python3 -B pwo1_tables.py -> pwo1_tables.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import numpy as np, pwo1_gal as g, pwo1_grade1 as g1
OUT = []; say = lambda x='': (print(x), OUT.append(x)); tz = getattr(np, 'trapezoid', None) or np.trapz; G = 4.30091e-6; med = lambda v: float(np.median(v)); W0 = lambda E: np.log1p(E) - E / (1 + E); LM = lambda v: np.array([x['lm'] for x in v]); four = lambda a: ' '.join('%+.2f' % med(a[:, k]) for k in (0, 6, 9, 10))
def hand(Mb, T, a0):
    """a point mass, all of it there, charge on the law out to where the pull falls to that moment's threshold: edge kpc, charge Msun, push's energy over what round orbits need, with and without the threshold's share taken off"""
    y = .08 / 1.08 * g.hub(T); y0 = y / (1 - y); r = np.geomspace(.05, 3000, 6000); gn = G * Mb / r**2; gg = .5 * (gn + np.sqrt(gn**2 + 4 * gn * a0)); E = gg / a0; M = gg * r**2 / G - Mb; k = E > y0; dM = np.gradient(M, r); w = a0**2 / G * r**2; n = tz((.5 * gg * r * dM)[k], r[k]); return r[k].max(), M[k].max(), tz((w * (W0(E) - W0(y0)))[k], r[k]) / n, tz((w * W0(E))[k], r[k]) / n
say('PWO1, tables beside the vote. Misses in dex, pull of the run over the law; four numbers = 2 kpc, R/4, R/2, R; middle of six histories')
for f, a in g.A0.items():
    a0 = a * 3.0857e19 / 1e6; V = [x for k, x in g1.D.items() if k.startswith(f + '|') and k.endswith('|s1|m0|e1|r1|x0|a0')]
    if len(V) < 336: say('\n%s: %d of 336 runs of the vote are in' % (f, len(V)))
    if not V: continue
    w = [abs(np.array(x['lm'])).max() for x in V]; q = [x['push'] / x['need'] for x in V if x['need'] > 0]; h = [x['warm'] / x['need'] for x in V if x['need'] > 0]
    say('\n%s: %d runs of the vote. On the law %d. Worst miss of a run: smallest %.3f, middle %.2f, largest %.2f dex. Push over need: 5, 50, 95 of a hundred %s, largest %.2f. Warmth lost while settling over need: %s' % (f, len(V), sum(x <= .1 for x in w), min(w), med(w), max(w), ' '.join('%.3f' % x for x in np.percentile(q, [5, 50, 95])), max(q), ' '.join('%.2f' % x for x in np.percentile(h, [5, 50, 95]))))
    say('  by hand, a full-grown point mass on the law (the ratio is nearly the same for every mass): ' + '; '.join('T %g: edge %.0f kpc, push over need %.2f, %.2f without the threshold\'s share' % (T, *[hand(1e11, T, a0)[k] for k in (0, 2, 3)]) for T in (1.65, 2.65, 4.75, 10.)))
    for tag, o, ds in [('push as it is', {}, g1.dials())] + [('push %g of a0' % s, dict(s=s), g1.dials()) for s in g.STR] + [('motion by decree, round orbits\' energy', dict(mode=6), g1.dials()), ('motion by decree, 1.5 times that', dict(mode=6, ef=1.5), g1.dials())]:
        first = True
        for d in ds:
            c = []
            for M in g.MM:
                x = [g1.get(f, M, i, g1.at(d, i), **o) for i in range(12)]
                if any(v is None for v in x): continue
                z = LM(x); b = abs(z); e = [med([v['push'] / v['need'] for v in y if v['need'] > 0] or [0]) for y in (x[:6], x[6:])]; c.append('%.0e on the law %d (%d, %d), inside R/2 alone %d, worst miss %.2f, push over need %.2f %.2f; supply 20 %s; supply 60 %s' % (M, (b.max(1) <= .1).sum(), (b[:6].max(1) <= .1).sum(), (b[6:].max(1) <= .1).sum(), (b[:, :10].max(1) <= .1).sum(), med(b.max(1)), *e, four(z[:6]), four(z[6:])))
            if c:
                if first: say('  -- ' + tag); first = False
                say('  %-28s ' % g1.name(d) + ('\n' + ' ' * 31).join(c))
say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_tables.out', 'w').write('\n'.join(OUT) + '\n')
