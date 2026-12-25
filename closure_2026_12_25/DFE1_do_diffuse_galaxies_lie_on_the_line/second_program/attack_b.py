#!/usr/bin/env python3
"""DFE1, second program: the attack on its own result. No votes. Run after the reading.  attack_b.py FOOT PART[,PART...]"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dfe1b as D
N = 600
def grp(t, tabs, w, X, q=None, eq=None, **k):
    q = t['q'] if q is None else q; eq = t['eq'] if eq is None else eq
    return D.Group(q[w], eq[w], t['W50'][w], t['eW'][w], t['sn'][w], {s: tabs[s][w].astype(float) for s in D.SIGS}, X, **k)
def lev(t, tabs, w, seed=5, X=None, **k):
    r = grp(t, tabs, w, np.ones((w.sum(), 1)) if X is None else X, **k).run(seed, N); return r['b'], np.sqrt(np.diag(r['C'])), r
def sets(foot, tag=''):
    t, tabs = D.load(foot, tag=tag); return t, tabs, t['U'] & t['alone'], ~t['U'] & t['alone']
def ratio(t, tabs):
    """log10 of width seen over the width the law asks edge-on, tilt not touched"""
    return np.log10(t['W50'] / tabs[8.][:, 20])
def fitline(t, tabs, O, U, cols, **k):
    c = np.array([t[x][U].mean() for x in cols]); X = np.c_[np.ones(O.sum()), np.array([t[x][O] for x in cols]).T - c]; return lev(t, tabs, O, X=X, **k)
def show(name, U, eU, l, el): e = np.sqrt(eU**2 + el**2 + .03**2); print('   %-58s level %+.3f+-%.3f  line %+.3f+-%.3f  gap %+.3f+-%.3f  (%.1f errors)' % (name, U, eU, l, el, U - l, e, (U - l) / e), flush=True)

def twins(foot):
    print('\n[1] TWINS (%s): every listed one beside its 8 nearest others; width seen over width asked edge-on; tilt never worked out' % foot)
    t, tabs, U, O = sets(foot); y = ratio(t, tabs); rng = np.random.default_rng(3)
    ls = np.log10(t['sn'])
    t['lD'] = np.log10(t['D'])   # distance, not signal: at one mass and distance the widest width that can be found is the same; signal itself holds the width
    for nme, cols, need in (('gas share, mass, axis ratio, distance', [('gs', .12), ('mb', .08), ('q', .06), ('lD', .06)], False), ('gas share, mass, axis ratio, signal', [('gs', .12), ('mb', .08), ('q', .06), (None, .10)], False),
                            ('the same, own pictures and atlas shapes', [('gs', .12), ('mb', .08), ('q2', .06), (None, .10)], True),
                            ('gas share, mass, axis ratio, signal, spread of stars', [('gs', .20), ('mb', .12), ('q', .08), (None, .15), ('mu', .35)], True)):
        u = np.where(U & (np.isfinite(t['mu']) if need else True))[0]; o = np.where(O & (np.isfinite(t['mu']) if need else True))[0]
        M = lambda i: np.array([(ls if c is None else t[c])[i] / s for c, s in cols]).T
        A, B = M(u), M(o); d = ((A[:, None] - B[None])**2).sum(2); j = np.argsort(d, 1)[:, :8]; near = np.sqrt(np.take_along_axis(d, j, 1)).max(1) < 2.5
        diff = y[u] - np.median(y[o][j], 1); b = [np.median(rng.choice(diff[near], near.sum())) for _ in range(2000)]
        off = (A[:, None] - B[j])[near].mean((0, 1)) * np.array([s for _, s in cols])
        print('   %-52s listed %d of %d with near twins; middle gap in width %+.3f+-%.3f, mean %+.3f; left over in matching %s; listed slower than their twins\' middle: %d of %d' % (nme, near.sum(), len(u), np.median(diff[near]), np.std(b), diff[near].mean(), np.round(off, 2), (diff[near] < 0).sum(), near.sum()))

def noshape(foot):
    print('\n[2] NO AXIS RATIOS AT ALL (%s): width seen over width asked edge-on, middle-line fits' % foot)
    from scipy.optimize import minimize
    t, tabs, U, O = sets(foot); y = ratio(t, tabs); mu = np.isfinite(t['mu']); df = mu & (t['mu'] >= 24.3) & (t['kpc'] >= 1.5); rng = np.random.default_rng(4)
    def lad(X, z):
        b = np.linalg.lstsq(X, z, rcond=None)[0]
        for _ in range(60): w = 1 / np.maximum(abs(z - X @ b), 1e-3); b = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ z)
        return b
    print('   axis ratio, mean: listed %.2f, unlisted as diffuse %.2f, listed and unlisted diffuse together %.2f, others not diffuse with a size %.2f' % (t['q'][U].mean(), t['q'][O & df].mean(), t['q'][(U | O) & df].mean(), t['q'][O & mu & ~df].mean()))
    for nme, a, o in (('listed ones against all others', U, O), ('all diffuse, listed or not, against others not diffuse', (U | O) & df, O & mu & ~df), ('all diffuse but the listed by their own share of 1/2', None, None), ('unlisted diffuse alone against others not diffuse', O & df, O & mu & ~df)):
        if a is None: continue
        w = a | o; X = np.c_[np.ones(w.sum()), a[w], t['gs'][w] - 1.26, t['mb'][w] - 9.15]; b = lad(X, y[w]); bs = []
        for _ in range(300): k = rng.integers(0, w.sum(), w.sum()); bs.append(lad(X[k], y[w][k]))
        s = np.std(bs, 0); print('   %-58s n %d / %d: gap %+.3f+-%.3f, slope on gas share %+.3f+-%.3f, mass %+.3f+-%.3f' % (nme, a.sum(), o.sum(), b[1], s[1], b[2], s[2], b[3], s[3]))

def diffuse(foot):
    print('\n[3] THE OTHERS AS DIFFUSE AS THE LISTED ONES (%s; 24.3 mag up, 1.5 kpc up), and the bright discs' % foot)
    t, tabs, U, O = sets(foot); mu = np.isfinite(t['mu']); df = mu & (t['mu'] >= 24.3) & (t['kpc'] >= 1.5); DU = O & df
    show_ = lambda n, w: (lambda r: print('   %-44s n %3d level %+.3f+-%.3f  mean gas share %.2f mass %.2f spread %.2f axis ratio %.2f' % (n, w.sum(), r[0][0], r[1][0], t['gs'][w].mean(), t['mb'][w].mean(), t['mu'][w].mean() if np.isfinite(t['mu'][w]).all() else np.nan, t['q'][w].mean()), flush=True))(lev(t, tabs, w))
    show_('unlisted, as diffuse', DU); show_('listed, as diffuse', U & df); show_('all diffuse together', (U | O) & df)
    for a, b in ((1.0, 9), ): show_('unlisted, as diffuse, gas share 1.0 up', DU & (t['gs'] > a))
    show_('others with bright discs (below 22.5)', O & mu & (t['mu'] < 22.5)); show_('others, gas share 1.0 up', O & (t['gs'] > 1.0)); show_('others, gas share below 0.5', O & (t['gs'] < .5))
    b, e, _ = fitline(t, tabs, O & mu & ~df, DU, ('gs', 'mb')); u, eu, _ = lev(t, tabs, DU); show('unlisted diffuse against the line of the not diffuse', u[0], eu[0], b[0], e[0])
    w = U & mu; X = np.c_[np.ones(w.sum()), t['gs'][w] - t['gs'][w].mean(), t['mu'][w] - t['mu'][w].mean()]; b, e, _ = lev(t, tabs, w, X=X); print('   slopes inside the listed ones: gas share %+.3f+-%.3f, spread of stars %+.3f+-%.3f per mag' % (b[1], e[1], b[2], e[2]))

def tail(foot):
    print('\n[4] ARE THE LISTED ONES THE SLOW TAIL OF THE OTHERS? (%s)' % foot)
    t, tabs, U, O = sets(foot); b, e, r = fitline(t, tabs, O, U, ('gs', 'mb')); c = np.array([t['gs'][U].mean(), t['mb'][U].mean()])
    pl = lambda w: np.c_[np.ones(w.sum()), t['gs'][w] - c[0], t['mb'][w] - c[1]] @ b
    def places(w):
        g = grp(t, tabs, w, np.ones((w.sum(), 1))); P, _ = g.tilt(r['th']); T = g.table(r['th'][6]); g.Wbar = np.maximum(T[:, 16], 30.); return g.place(np.clip(pl(w), -1.2, .28), P, T, r['th'][5])[0]
    uU, uO = places(U), places(O); near = O & (abs(t['gs'] - c[0]) < .3) & (abs(t['mb'] - c[1]) < .2); uN = places(near); ed = np.linspace(0, 1, 6)
    print('   place of the width seen in what the line of the others asks (0 slow, 1 fast), five equal bins')
    for n, u in (('listed', uU), ('others', uO), ('others of like gas share and mass', uN)): print('     %-36s n %4d  %s   slowest tenth %.2f, slowest twentieth %.2f' % (n, len(u), np.histogram(u, ed)[0], (u < .1).mean(), (u < .05).mean()))
    slow = np.where(near)[0][uN < .1]; print('   others of like mass and gas share in the slowest tenth: %d; listed there: %d. Middle spread of stars of these slow others (where known) %.2f (n %d), of all like ones %.2f' % (len(slow), (uU < .1).sum(), np.nanmedian(t['mu'][slow]), np.isfinite(t['mu'][slow]).sum(), np.nanmedian(t['mu'][near])))
    # put the listed back among the others: does one spread of speeds hold both?
    w = U | O; X = np.c_[np.ones(w.sum()), t['gs'][w] - c[0], t['mb'][w] - c[1]]; b2, e2, r2 = lev(t, tabs, w, X=X); print('   listed put back among the others: line at their place %+.3f+-%.3f, slope on gas share %+.3f+-%.3f (without them %+.3f, %+.3f)' % (b2[0], e2[0], b2[1], e2[1], b[0], b[1]))
    w = U | near; b2, e2, r2 = lev(t, tabs, w); r3 = lev(t, tabs, near); print('   of like gas share and mass: others alone %+.3f+-%.3f (n %d), with the listed %+.3f+-%.3f' % (r3[0][0], r3[1][0], near.sum(), b2[0], e2[0]))

def choices(foot):
    print('\n[5] SINGLE CHOICES (%s): what would turn the word?' % foot)
    t, tabs, U, O = sets(foot); mu = np.isfinite(t['mu']); lin = fitline(t, tabs, O, U, ('gs', 'mb')); base = lev(t, tabs, U); show('as read', base[0][0], base[1][0], lin[0][0], lin[1][0])
    a, ea, _ = lev(t, tabs, U, q=np.where(np.isfinite(t['q2']), t['q2'], t['q'])); show('listed: own pictures; others: SDSS', a[0], ea[0], lin[0][0], lin[1][0])
    q1 = 1 - 1e-3 * np.ones(len(t['q'])); g = grp(t, tabs, U, np.ones((U.sum(), 1)), q=np.full(len(t['q']), .5), eq=np.full(len(t['q']), .3)); th = lin[2]['th'].copy(); th[2] = .2; th[3] = 0; th[4] = .4
    for nme, lean in (('listed at random tilts, no word from shape', 0.), ('listed all leaning hard to face-on (lean 3)', 3.), ('listed leaning beyond what is allowed (lean 6)', 6.)):
        # tilts drawn from the lean alone
        pr = np.exp(lean * D.COS); pr /= pr.sum(); g.tilt = lambda x, pr=pr: (np.repeat(pr[None], g.n, 0), 0.); r = g.solve(lin[2]['th'], base[0].copy()); show(nme + ', middle sin tilt %.2f' % np.interp(.5, np.cumsum(pr), D.SIN), r[0][0], np.sqrt(r[1][0, 0]), lin[0][0], lin[1][0])
    for f in (5., 8., 11.):
        w = U & (t['eW'] < f); r = lev(t, tabs, w); show('listed with width errors below %g km/s (n %d)' % (f, w.sum()), r[0][0], r[1][0], lin[0][0], lin[1][0])
    ms = t['msM']; y = dict(t); y['gs'] = np.log10(1.33 * 10**t['mh'] / 10**ms); w = O & np.isfinite(ms); l = fitline(y, tabs, w, U & np.isfinite(ms), ('gs', 'mb')); show('gas share from the McGaugh star masses on both sides', base[0][0], base[1][0], l[0][0], l[1][0])
    t2, T2, U2, O2 = sets(foot, '_f2'); l = fitline(t2, T2, O2, U2, ('gs', 'mb')); show('others with poor SDSS pictures added (n %d)' % O2.sum(), base[0][0], base[1][0], l[0][0], l[1][0])
    w = O2 & (t2['flag'] == 2); l = fitline(t2, T2, w, U2, ('gs', 'mb')); show('only others with poor SDSS pictures (n %d)' % w.sum(), base[0][0], base[1][0], l[0][0], l[1][0])
    w = U & (t['flag'] == 1); r = lev(t, tabs, w); show('only listed with good SDSS pictures (n %d)' % w.sum(), r[0][0], r[1][0], lin[0][0], lin[1][0])
    w = U & (t['flag'] == 2); r = lev(t, tabs, w); show('only listed with poor SDSS pictures (n %d)' % w.sum(), r[0][0], r[1][0], lin[0][0], lin[1][0])
    y = dict(t); y['lD'] = np.log10(t['D']); l = fitline(y, tabs, O, U, ('gs', 'mb', 'lD')); show('others\' line also in distance', base[0][0], base[1][0], l[0][0], l[1][0]); print('      slope on log distance: %+.3f+-%.3f' % (l[0][3], l[1][3]))
    w = O & (abs(t['gs'] - t['gs'][U].mean()) < .3) & (abs(t['mb'] - t['mb'][U].mean()) < .2); r = lev(t, tabs, w); show('no line: others within 0.3 in gas share, 0.2 in mass (n %d)' % w.sum(), base[0][0], base[1][0], r[0][0], r[1][0])
    for dm in (-.5, .5):
        y = dict(t); y['mu'] = t['mu'] + dm * t['U']; US, OS = U & mu, O & mu; l = fitline(y, tabs, OS, US, ('gs', 'mb', 'mu')); u = lev(t, tabs, US); show('second reading, listed %+.1f mag in spread of stars' % dm, u[0][0], u[1][0], l[0][0], l[1][0])
    US = U & mu; w = O & mu & (abs(t['mu'] - t['mu'][US].mean()) < .6) & (t['gs'] > .8); u = lev(t, tabs, US); r = lev(t, tabs, w); show('no plane: others within 0.6 mag in spread and 0.8 up in gas share (n %d)' % w.sum(), u[0][0], u[1][0], r[0][0], r[1][0])

def spread(foot):
    """added after the reading: the listed ones' level leans on how widely their speeds spread, since lines too wide to be found are allowed for"""
    print('\n[6] LEVEL AGAINST SPREAD OF SPEEDS (%s); added after the reading' % foot)
    t, tabs, U, O = sets(foot); lin = fitline(t, tabs, O, U, ('gs', 'mb')); Wm = t['W50'] * (t['sn'] / 6.5)**2
    print('   others: spread of speeds %.3f dex; listed: %d of %d have a widest width that could be found less than 1.3 times the one seen (others %.0f%%)' % (lin[2]['th'][5], (U & (Wm < 1.3 * t['W50'])).sum(), U.sum(), 100 * (O & (Wm < 1.3 * t['W50'])).sum() / O.sum()))
    for s in (.05, .08, .11, .14, .17, .20, .24):
        g = grp(t, tabs, U, np.ones((U.sum(), 1))); r = g.run(5, N, {5: s}); best = max(g.solve(r['th'], r['b'])[2], -999)
        show('listed spread held at %.2f dex (fit %.1f, evenness %.1f)' % (s, best, r['chi']), r['b'][0], np.sqrt(r['C'][0, 0]), lin[0][0], lin[1][0])
def nine(foot):
    """added after the reading: signal 9 up on both sides, the widest width that could be found moved to signal 9 as well"""
    print('\n[10] SIGNAL 9 UP ON BOTH SIDES (%s); added after the reading' % foot)
    t, tabs, U, O = sets(foot); g = t['sn'] >= 9; t['sn'] = t['sn'] * 6.5 / 9; l = fitline(t, tabs, O & g, U & g, ('gs', 'mb'))
    for cut in (True, False):
        q = grp(t, tabs, U & g, np.ones(((U & g).sum(), 1)), cut=cut).run(5, N); show('listed %d, others %d, %s' % ((U & g).sum(), (O & g).sum(), 'lost lines allowed for' if cut else 'listed: no allowance (biased low)'), q['b'][0], np.sqrt(q['C'][0, 0]), l[0][0], l[1][0])

def power(foot):
    """added after the reading: made-up skies with listed speeds spread as widely as the real ones seem to be"""
    import inspect
    src = inspect.getsource(D.sky); assert src.count("sg=rng.uniform(.04, .12)") == 1
    print('\n[7] MADE-UP SKIES WITH A WIDE SPREAD AMONG THE LISTED (%s); added after the reading' % foot)
    for sg in (.15, .19):
        ns = dict(vars(D)); exec(src.replace("sg=rng.uniform(.04, .12)", "sg=(%g if g == 'U' else rng.uniform(.04, .12))" % sg), ns)
        for world in D.WORLDS[:2]:
            R = []
            for k in range(300, 304):
                t, tabs, U, O, d, par = ns['sky'](world, k, foot); r = D.readings(t, tabs, U, O, 500, seed=k); R.append((r['r1']['U'] - np.median(d[U]), r['r1']['gap'], r['r1']['err'], r['r1']['word']))
            print('   spread %.2f, %-24s level come back less true %s  gap %s  error %s  words %s' % (sg, world, np.round([x[0] for x in R], 2), np.round([x[1] for x in R], 2), np.round([x[2] for x in R], 2), [x[3] for x in R]), flush=True)

def signal(foot):
    """added after the reading: skies whose listed galaxies have signals as low as the real ones, where a line a little wider is lost"""
    import inspect
    src = inspect.getsource(D.sky); o1 = "sg=rng.uniform(.04, .12)"; o2 = "np.sqrt(tabs[8.][i, 15] / ww)"; assert src.count(o1) == 1 and src.count(o2) == 1
    t, tabs, U, O = sets(foot); f = lambda s, w: np.percentile((s[w] / 6.5)**2, [25, 50, 75]).round(2)
    print('\n[8] MADE-UP SKIES WITH REAL-LIKE SIGNALS OF THE LISTED (%s); added after the reading' % foot); print('   widest width that could be found over the width seen, quartiles: listed %s others %s' % (f(t['sn'], U), f(t['sn'], O)))
    for sg in (.08, .15):
        ns = dict(vars(D)); exec(src.replace(o1, "sg=(%g if g == 'U' else rng.uniform(.04, .12))" % sg).replace(o2, "np.sqrt(tabs[8.][i, 8 if t['U'][i] else 15] / ww)"), ns)
        for world in D.WORLDS[:2]:
            R = []; Q = []
            for k in range(400, 406):
                t, tabs, U, O, d, par = ns['sky'](world, k, foot); Q.append(f(t['sn'], U)); r = D.readings(t, tabs, U, O, 500, seed=k); R.append((r['r1']['U'] - np.median(d[U]), r['r1']['gap'], r['r1']['err'], r['r1']['word']))
            print('   spread %.2f, %-24s room for wider lines %s; level less true %s  gap %s  error %s  words %s' % (sg, world, np.mean(Q, 0).round(2), np.round([x[0] for x in R], 2), np.round([x[1] for x in R], 2), np.round([x[2] for x in R], 2), [x[3] for x in R]), flush=True)

def lost(foot):
    """added after the reading: hold the listed ones ON the line of the others and ask what that costs"""
    print('\n[9] THE LISTED ONES PUT ON THE LINE OF THE OTHERS (%s); added after the reading' % foot)
    t, tabs, U, O = sets(foot); lin = fitline(t, tabs, O, U, ('gs', 'mb'))[0][0]; g = grp(t, tabs, U, np.ones((U.sum(), 1))); r0 = g.run(5, N); th0 = r0['th']
    def look(th, lev_):
        P, ll = g.tilt(th); T = g.table(th[6]); g.Wbar = np.maximum(T[:, 16], 30.); d = np.full(g.n, lev_); u, _ = g.place(d, P, T, th[5])
        x = np.minimum(D.SIN[None] * 10**lev_ / .05, len(D.SGRID) - 1.001); j = x.astype(int); a, b = T[g.I, j], T[g.I, j + 1]; w = a + (b - a) * (x - j); dw = (b - a) * x
        e = np.sqrt(g.eW[:, None]**2 + (th[5] * 2.302585 * dw)**2); found = (P * D.ndtr((g.Wm[:, None] - w) / e)).sum(1)
        c = [np.histogram(u[h], np.linspace(0, 1, 6))[0] for h in (g.hi, ~g.hi)]; chi = sum(((k - k.sum() / 5)**2 / (k.sum() / 5)).sum() for k in c)
        return u, found, chi, ll
    for s in (.08, .11, .14, .17, .20, .24):
        th = th0.copy(); th[5] = s; u, f, chi, ll = look(th, lin); z = (u.mean() - .5) * np.sqrt(12 * g.n)
        print('   spread %.2f dex, on the line (%+.3f): mean place %.3f (%.1f errors from 1/2), evenness %.1f, lines lost for each one found %.2f; bins of place %s' % (s, lin, u.mean(), z, chi, (1 / f).mean() - 1, np.histogram(u, np.linspace(0, 1, 6))[0]))
    b, C, _, chi, u = g.solve(th0, r0['b']); u, f, chi, ll = look(th0, b[0]); print('   as fitted: spread %.2f, level %+.3f, evenness %.1f, lines lost for each one found %.2f' % (th0[5], b[0], chi, (1 / f).mean() - 1))

def same(foot):
    """added after the reading: both readings with one spread of speeds for listed and others"""
    print('\n[11] ONE SPREAD OF SPEEDS FOR ALL (%s); added after the reading' % foot)
    t, tabs, U, O = sets(foot)
    for s in (.085, .11, .14):
        r = D.readings(t, tabs, U, O, N, seed=9, fix={5: s}); a, b = r['r1'], r['r2']
        print('   spread %.3f: gas share gap %+.3f+-%.3f %s; with spread of stars gap %+.3f+-%.3f %s; %s; evenness U %.1f O %.1f' % (s, a['gap'], a['err'], a['word'], b['gap'], b['err'], b['word'], r['lane'], a['chiU'], a['chiO']), flush=True)

PARTS = dict(twins=twins, noshape=noshape, diffuse=diffuse, tail=tail, choices=choices, spread=spread, power=power, signal=signal, lost=lost, nine=nine, same=same)
if __name__ == '__main__':
    assert os.path.exists(os.path.join(D.HERE, 'dfe1b.json')), 'read first'
    for p in (PARTS if len(sys.argv) < 3 else sys.argv[2].split(',')): PARTS[p](sys.argv[1])
