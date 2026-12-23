"""After the frozen reading: random points through the lenses' own rule. arguments: places, or repaired2 (random points that keep part 2),
repaired12 (both parts, nothing off for around), plain (same new places, no rule), norule (all four groups, plain random points)."""
import sys
import analysis
from analysis import *
np.set_printoptions(precision=2, suppress=True, linewidth=170)
mode = sys.argv[1]
def swap(D, j):
    """put the empty places kept by rule j in place of the plain random points of the lone lenses"""
    for surv, c in (('kids', slice(0, 1)), ('decade', slice(1, 5))):
        f = [np.load(os.path.join(WB, 'places_%s_%d.npz' % (surv, i))) for i in range(8)]
        q = np.concatenate([a['q'] for a in f])
        A = {k: np.concatenate([a[k][:, j] for a in f]).astype(float) for k in ('W', 'T', 'X', 'Wok', 'npl', 'nok')}
        zz = z[q]
        if surv == 'kids': fT, fW = np.interp(zz, ZF, FF)[:, None, None], 1.
        else:
            nor = (d['ra'][q] > 95) & (d['ra'][q] < 285)
            fT = (DA(zz)[:, None]*np.where(nor[:, None], beta(zz, 0), beta(zz, 1))/C24PG)[:, :, None]
            fW = fT**2
        k = 1/np.maximum(A['npl'], 1)[:, None, None]
        D.RW[q, c], D.RT[q, c], D.RX[q, c] = A['W']*fW*k, A['T']*fT*k/1e6, A['X']*fT*k/1e6
        has = (D.CL[q, c].sum((1, 2)) > 0) & (A['nok'] > 5)
        D.CL[q, c] *= has[:, None, None]
        D.CR[q, c] = A['Wok']*fW*(has/np.maximum(A['nok'], 1))[:, None, None]
    return D
if mode == 'places':
    ALL = slice(0, 5)
    NM = ('no rule', 'part 1', 'part 2', 'both')
    a0 = A0['canonical']
    u = light(lm+.35, a0)
    m = at(forecast(a0), lm)
    SEL = (('new', grp == 0), ('old', grp == 1), ('new and old', grp <= 1), ('new, z below 0.2', (grp == 0) & (z < .2)), ('new, z above 0.2', (grp == 0) & (z >= .2)),
           ('new, star mass below 10.4', (grp == 0) & (lm < 10.4)), ('new, star mass above 10.4', (grp == 0) & (lm >= 10.4)))
    keep = {}
    for j in range(4):
        D = swap(Data(), j)
        for nm, s in SEL:
            r, x = Row(D, s, u, sig='randT'), Row(D, s, u, sig='randX')
            M = r.den(m)
            keep[nm, j] = [np.stack([ratio(v.N, M, c, k) for k in (NEAR, FAR)]+[ratio(v.N, M, c, slice(i, i+1)) for i in range(NR)], 1) for v in (r, x) for c in (ALL, slice(0, 1), slice(1, 5))]
        del D
    print('LIGHT ROUND EMPTY PLACES over the law light (canonical), by the part of the rule they keep')
    for nm, s in SEL:
        for j in range(4):
            y = keep[nm, j][0]
            e = np.sqrt(np.diag(jk(y)))
            c = keep[nm, j][3][0]
            print('%-26s %-8s near %6.3f +- %.3f far %6.3f +- %.3f | rings' % (nm, NM[j], y[0, 0], e[0], y[0, 1], e[1]), y[0, 2:], '| cross near %.3f far %.3f | far KiDS %.3f DECADE %.3f' % (c[0], c[1], keep[nm, j][1][0, 1], keep[nm, j][2][0, 1]))
            if j:
                w = y-keep[nm, 0][0]
                e = np.sqrt(np.diag(jk(w)))
                print('%-26s   less no rule: near %.3f +- %.3f far %.3f +- %.3f | rings' % ('', w[0, 0], e[0], w[0, 1], e[1]), w[0, 2:], '+-', e[2:])
else:
    s = open(os.path.join(HERE, 'reading.py')).read()
    s = s.replace('from analysis import *', '')
    j = {'plain': 0, 'repaired2': 2, 'repaired12': 3, 'norule': None}[mode]
    s = s.replace('D = Data()', 'D = Data()' if j is None else 'D = swap(Data(), %d)' % j)
    if mode == 'repaired12': s = s.replace("btimes=1.", "btimes=0.")
    if mode == 'norule':
        s = s[:s.index("    main = row('MAIN'")]+"""    every = grp >= 0
    row('all, nothing off for around', sel=every, tag='every', btimes=0., full=True)
    row('all, b of new and alone', sel=every, tag='every', full=True)
    bs[('every', 0, 5, 'std')] = fitb(D, every)
    row('all, b of all', sel=every, tag='every', bsel='every')
    for nm, t in (('all new', (grp == 0) | (grp == 2)), ('all old', (grp == 1) | (grp == 3)), ('all, z below 0.2', z < .2), ('all, z above 0.2', z >= .2), ('all, no flagged satellite', ~d['flagged_satellite'])):
        row(nm+', nothing off', sel=t, tag=nm, btimes=0.); row(nm+', b of new and alone', sel=t, tag=nm)
"""
    else:
        s = s[:s.index("    for g, nm, bb in")]
        s += """    row('  old, z below 0.2', sel=(grp == 1) & (z < .2), tag='o1'); row('  new and old, z below 0.2', sel=lone & (z < .2), tag='l1'); row('  new and old, z above 0.2', sel=lone & (z >= .2), tag='l2')
"""
        # the same rows for new and old together
        i, k = s.index("    print('rows')"), s.index("    print('not on the list")
        t = s[i:k].replace('new & s', 'lone & s').replace("tag=nm)", "tag='L'+nm)").replace("row(nm, **k)", "row(nm, **dict(dict(sel=lone, tag='lone'), **k))")
        t = t.replace("print('rows')", "main = row('NEW AND OLD', sel=lone, tag='lone'); print('rows, new and old together')").replace("print('LANE WORD (%s)", "print('WORD, NEW AND OLD (%s)")
        t = t.replace(", R('law ended at 2 Mpc', mod=2)", '')
        s += t
        s = s.replace("r.den(m2) if tag == 'new' else None", "r.den(m2) if tag in ('new', 'lone') else None")
    exec(compile(s, 'reading.py changed by reading_a1.py', 'exec'))
