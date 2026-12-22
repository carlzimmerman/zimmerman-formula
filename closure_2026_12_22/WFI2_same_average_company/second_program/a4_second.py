"""WFI2 addendum A4, second program, part 1: the addendum as written.
Run: nice -n 10 python3 a4_second.py   (writes a4_second.out and .json)"""
from a4_lib import *

WD = {0: 'NO HALO WORLD TRIED FITS', 1: 'A HALO WORLD FITS', 2: 'NOT SETTLED'}


def judge18(sw, su, LNw, LNu, k=None):
    n = 18 if k is None else len(k)
    cw = table(sw['x'], sw['r'], sw['cov'], LNw, k, vs=[0])[:, 0]
    cu = table(su['x'], su['r'], su['cov'], LNu, k, vs=[0])[:, 0]
    pw, pu = chi2d.sf(cw, n), chi2d.sf(cu, n)
    w = 0 if (pw < .01).all() and (pu < .01).all() else 1 if (pw >= .05).any() else 2
    return cw, pw, cu, pu, w


def main():
    P = Tee(os.path.join(HERE, 'a4_second.out'))
    J = {}
    P('WFI2 addendum A4, second program, part 1')
    sw, su = sky18(True), sky18(False)
    R_ = worlds()
    LNw, LNu = Lines(R_, sw['r']), Lines(R_, su['r'])
    e = np.sqrt(np.diag(sw['cov']))
    P(' weights: mean weight of companions inside 500 kpc, red / blue: ' + '  '.join('%s %.3f / %.3f' % ((SAMPLES[si][0],) + tuple(
        a4_weights(t)[(t['R'] < 500) & (t['q'][t['h']] == q) & (t['m'][t['h']] > 10.6)].mean() for q in (True, False))) for si, t in ((i, sky_table(i)) for i in range(3))))
    P(' sky, weighted    speeds ' + fmt(sw['x'][:9])); P('                  +-     ' + fmt(e[:9]))
    P('                  places ' + fmt(sw['x'][9:])); P('                  +-     ' + fmt(e[9:]))
    P('                  ln company ratio ' + fmt(sw['r'], 2))
    P(' sky, unweighted  speeds ' + fmt(su['x'][:9])); P('                  places ' + fmt(su['x'][9:])); P('                  ln company ratio ' + fmt(su['r'], 2))
    mean = lambda x, E: tuple((lambda w: (x @ w / w.sum(), np.sqrt(w @ E @ w) / w.sum()))(1 / np.diag(E)))
    P(' weighted means: speeds %+.3f +- %.3f, places %+.3f +- %.3f' % (mean(sw['x'][:9], sw['cov'][:9, :9]) + mean(sw['x'][9:], sw['cov'][9:, 9:])))
    cw, pw, cu, pu, w = judge18(sw, su, LNw, LNu)
    P('\n family          weighted chi2 / chance     unweighted chi2 / chance    speeds alone  places alone (9 each)   mean line speeds, places   classes read outside the reach of m')
    for i, f in enumerate(FAM):
        L = LNw.line(f, sw['r'])
        lo, hi = LNw.reach[f]
        C = sw['cov'] + LNw.noise(f)
        P('  a %.2f b %.1f     %6.1f  %.5f            %6.1f  %.5f            %6.1f       %6.1f              %+.3f  %+.3f                 %d' % (
            f[0], f[1], cw[i], pw[i], cu[i], pu[i], chi(sw['x'], L, C, range(9)), chi(sw['x'], L, C, range(9, 18)), mean_line(L[:9], sw, 0), mean_line(L[9:], sw, 9), ((sw['r'] < lo) | (sw['r'] > hi)).sum()))
    P(' the simulation\'s own colours: chi2 %.1f weighted, %.1f unweighted' % (chi(sw['x'], LNw.line('own', sw['r']), sw['cov'] + LNw.noise('own')), chi(su['x'], LNu.line('own', su['r']), su['cov'] + LNu.noise('own'))))

    with get_context('spawn').Pool(3) as pool:
        X, R9 = mocks((.3, 0.), 0, 40, sw['r'], pool)
    c = np.array([chi(X[i], LNw.line((.3, 0.), R9[i]), sw['cov'] + LNw.noise((.3, 0.))) for i in range(40)])
    n1 = int((chi2d.sf(c, 18) > .01).sum())
    # the same, asking what the full verdict would be: is any family above 5 per cent?
    anyf = [chi2d.sf(table(X[i], R9[i], sw['cov'], LNw, vs=[0])[:, 0], 18) for i in range(40)]
    P('\n CHECK: made-up skies from a .3 b 0: true family above 1 per cent in %d of 40 (36 needed): %s; mean chi2 %.1f for 18' % (n1, 'pass' if n1 >= 36 else 'FAIL', c.mean()))
    P('        some family above 5 per cent in %d of 40; every family below 1 per cent in %d of 40' % (sum((q >= .05).any() for q in anyf), sum((q < .01).all() for q in anyf)))
    P('\n WORD: ' + (WD[w] if n1 >= 36 else 'no word, check failed (would be %s)' % WD[w]))
    J.update(sky=sw['x'].tolist(), err=e.tolist(), r=sw['r'].tolist(), chi_w=dict(zip(map(str, FAM), cw.tolist())), chi_u=dict(zip(map(str, FAM), cu.tolist())), check=n1, word=WD[w])
    P('\n ROWS (weighted; best family)')

    def row(nm, a, b, La, Lb, k=None):
        x = judge18(a, b, La, Lb, k)
        i = x[0].argmin()
        P('  %-26s best a %.2f b %.1f  chi2 %.1f for %d, chance %.5f; unweighted best chance %.5f   %s' % (nm, *FAM[i], x[0][i], 18 if k is None else len(k), x[1][i], x[3].max(), WD[x[4]]))
        J.setdefault('rows', {})[nm] = [WD[x[4]], float(x[0][i]), float(x[1][i])]
        return x[4]
    v = [row('main', sw, su, LNw, LNu)]
    for q, nm in ((0, 'places inside 100 kpc'), (2, 'places inside 200 kpc')):
        a, b = sky18(True, rin=q), sky18(False, rin=q)
        v.append(row(nm, a, b, Lines(R_, a['r'], rin=q), Lines(R_, b['r'], rin=q)))
    a, b = sky18(True, pure=True), sky18(False, pure=True)
    v.append(row('purer colours', a, b, Lines(R_, a['r']), Lines(R_, b['r'])))
    a, b = sky18(True, margin=0.), sky18(False, margin=0.)
    R0 = worlds(margin=0.)
    v.append(row('margin 0', a, b, Lines(R0, a['r']), Lines(R0, b['r'])))
    v.append(row('above 11.2 left out', sw, su, LNw, LNu, [i for i in range(18) if i % 3 != 2]))
    P(' FRAGILE: %s' % ('yes' if w == 0 and 1 in v else 'no'))
    # noise of the company ratio carried along
    f = FAM[cw.argmin()]
    out = []
    for f in FAM:
        d = np.array([sw['xb'][i] - LNw.line(f, sw['rb'][i]) for i in range(NBOOT_SKY)])
        out.append(chi(sw['x'], LNw.line(f, sw['r']), np.cov(d.T) + LNw.noise(f)))
    P(' not asked for: noise of the company ratio carried into the errors: chi2 by family ' + ' '.join('%.1f' % x for x in out) + '; best chance %.5f' % chi2d.sf(min(out), 18))
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
    json.dump(J, open(os.path.join(HERE, 'a4_second.json'), 'w'), indent=1, default=float)


def mean_line(L, s, k):
    w = 1 / np.diag(s['cov'])[k:k + 9]
    return L @ w / w.sum()


if __name__ == '__main__':
    main()
