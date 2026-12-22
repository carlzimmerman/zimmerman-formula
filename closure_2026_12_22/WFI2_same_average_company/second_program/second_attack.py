"""WFI2, second program: attacks on the result (post hoc, no word).
1 errors: whole patches of sky redrawn, and the noise of the company ratio carried into the lines.
2 the inner share of companions, blue against red: do the late halos that explain the offsets fit the PLACES of the companions?
3 how strong is the late-halo link in the simulation's own colours?
Run: nice -n 10 python3 second_attack.py ; and for a noisier star-mass scale
WFI2_SCAT=0.15 WFI2_CACHE=<another folder> nice -n 10 python3 second_attack.py"""
import second_stage2 as Q
from second_stage2 import *
import pairs, second

SCAT = float(os.environ.get('WFI2_SCAT', '0'))
if SCAT:
    def noisy_map(si):
        """extra scatter between simulated and DESI star mass before the numbers per volume are matched"""
        name, z1, z2, mc = SAMPLES[si]
        s = load_sky()
        ds = np.sort(s['m'][(s['z'] > z1) & (s['z'] < z2)])[::-1]
        c = load_sim()
        lm = np.log10(c['obs_sm']) + SCAT * np.random.default_rng(31).standard_normal(len(c))
        o = np.argsort(-lm)
        n = (np.arange(len(lm)) + .5) / (BOX / HSIM) ** 3 * volume(z1, z2)
        out = np.empty(len(lm))
        out[o] = np.interp(n, np.arange(len(ds)) + .5, ds)
        return out, np.interp(mc, out[o][::-1], lm[o][::-1])
    pairs.star_map = second.star_map = Q.star_map = noisy_map


def patches(t, n=64):
    """n patches of sky with equal numbers of hosts"""
    g = np.zeros(len(t['m']), int)
    parts = [np.arange(len(g))]
    k = 0
    while len(parts) < n:
        new = []
        for p in parts:
            v = t['ra'][p] if k % 2 == 0 else t['dec'][p]
            o = p[np.argsort(v)]
            new += [o[:len(o) // 2], o[len(o) // 2:]]
        parts = new
        k += 1
    for i, p in enumerate(parts):
        g[p] = i
    return g


def patch_boot(nb=300, n=64):
    Y, R_ = [], []
    for si in range(3):
        t = prep(sky_table(si))
        lab = sky_labels(t)
        g = patches(t, n)
        rng = np.random.default_rng(70)
        S = []
        for _ in range(nb):
            m = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
            S.append(stats(t, lab, m[g]))
        y, r, *_ = offsets(*[np.stack([x[i] for x in S]) for i in range(4)])
        Y.append(y[:, 0]); R_.append(r)
    return np.concatenate(Y, 1), np.concatenate(R_, 1)


def inner(t, lab, w=None, wp=None):
    """net companions at 30-150 kpc over those at 30-500 kpc, for the three blue classes and the red ones of the same star mass"""
    w = np.ones(len(lab)) if w is None else w
    pl = lab[t['h']]
    pw = w[t['h']] * (1 if wp is None else wp)
    out = np.empty((2, 3))
    c = np.zeros((3, NC))
    for i, (a, b) in enumerate(((30, 150), (30, 500), (700, 1000))):
        g = (pl >= 0) & (t['R'] > a) & (t['R'] < b)
        c[i] = np.bincount(pl[g], pw[g], NC)
    A0_, A1_, A2_ = 150. ** 2 - 900, 500. ** 2 - 900, 1000. ** 2 - 700. ** 2
    for k in range(3):
        for q, cl in enumerate(([k], RED_IN_BLUE[k])):
            x = c[:, cl].sum(1)
            out[q, k] = (x[0] - x[2] * A0_ / A2_) / (x[1] - x[2] * A1_ / A2_)
    return out


def innerjob(arg):
    si, target = arg
    t = prep2(load_simsample(si))
    share = blue_share(si)
    out = {'own': inner(t, label(t['m'], colour(t, share, 0, 0, own=True)))}
    for a in AS:
        res = []
        for i, m in enumerate(ms_of(a)):
            v, r = [], []
            for d in range(NDRAW):
                l = label(t['m'], late_colour(t, share, a, m, 1000 * int(10 * a) + 10 * i + d))
                v.append(inner(t, l))
                r.append(offsets(*hist2(t, l, None, [0]))[1])
            res.append((np.mean(v, 0), np.mean(r, 0)))
        k = np.argmin([np.abs(r - target).mean() for _, r in res])
        out[a] = res[k][0]
    # link held by the simulation's own colours, centrals of the blue bins
    rng = np.random.default_rng(3)
    g = np.where(t['cen'] & (t['m'] > 10.6) & (t['m'] < 11.7))[0]
    b = ((t['m'][g] - 10.6) / .05).astype(int)
    hb = ((np.log10(t['mh'][g]) - 11) / .1).astype(int)
    gs, gm, gc = gaussrank(t['ssfr'][g], b, rng), gaussrank(t['mh'][g], b, rng), gaussrank(t['con'][g], hb, rng)
    X = np.stack([gm, gc, -gaussrank(load_sim()['rank1'][t['idx'][g]], hb, rng)], 1)
    co = np.linalg.lstsq(X, gs, rcond=None)[0]
    return si, out, co


def crowd_weights(si, t):
    """0.8/completeness for every pair, completeness measured among all targets at the same separation and brightness round hosts
    with the same number of targets inside 300 kpc: neighbours in crowded places lose more redshifts"""
    fn = os.path.join(CACHE, 'crowd_%d.npz' % si)
    if not os.path.exists(fn):
        s = load_sky()
        ms = measured(s['flag'])
        d2r = np.pi / 180
        xyz = np.stack([np.cos(s['dec'] * d2r) * np.cos(s['ra'] * d2r), np.cos(s['dec'] * d2r) * np.sin(s['ra'] * d2r), np.sin(s['dec'] * d2r)], 1)
        tr = cKDTree(xyz)
        host = t['gid']
        DA = dang(s['z'][host]) * 1000
        nt = tr.query_ball_point(xyz[host], 2 * np.sin(300. / DA / 2), return_length=True) - 1
        mu = nt / np.maximum(np.pi * (300. / DA * 180 / np.pi) ** 2 * len(ms) / AREA, 1e-9)       # against the mean density
        qb = np.digitize(mu, np.quantile(mu, [.3, .6, .8, .9, .96, .99]))
        sh = (7, len(RBN) - 1, len(MBN) - 1)
        A = np.zeros((2,) + sh)
        for a in range(0, len(host), 3000):
            h = host[a:a + 3000]
            LL = tr.query_ball_point(xyz[h], 2 * np.sin(1000. / DA[a:a + 3000] / 2))
            i = np.repeat(np.arange(len(h)), [len(x) for x in LL])
            j = np.concatenate([np.asarray(x, int) for x in LL])
            sep = 2 * np.arcsin(np.clip(np.linalg.norm(xyz[h[i]] - xyz[j], axis=1) / 2, 0, 1)) * DA[a:a + 3000][i]
            ok = (j != h[i]) & (sep > 30) & (sep < 1000)
            i, j, sep = i[ok], j[ok], sep[ok]
            key = np.ravel_multi_index((qb[a + i], np.digitize(sep, RBN) - 1, np.clip(np.digitize(s['r'][j], MBN) - 1, 0, 4)), sh)
            A[0] += np.bincount(key, minlength=np.prod(sh)).reshape(sh)
            A[1] += np.bincount(key[ms[j]], minlength=np.prod(sh)).reshape(sh)
        np.savez(fn, A=A, qb=qb)
    f = np.load(fn)
    c = (f['A'][1] + 4 * .8) / (f['A'][0] + 4)
    s = load_sky()
    return .8 / c[f['qb'][t['h']], np.clip(np.digitize(t['R'], RBN) - 1, 0, 5), np.clip(np.digitize(s['r'][t['c']], MBN) - 1, 0, 4)], c, f['A']


def growthjob(arg):
    """the late-halo test again with the catalogue's own rank of recent growth of the halo (rank1) in place of the concentration"""
    si, target, a = arg
    t = prep2(load_simsample(si))
    share = blue_share(si)
    t['con'] = -load_sim()['rank1'][t['idx']]
    Y, R3, I = [], [], []
    for i, m in enumerate(ms_of(a)):
        for d in range(NDRAW):
            l = label(t['m'], late_colour(t, share, a, m, 1000 * int(10 * a) + 10 * i + d))
            y, r, *_ = offsets(*hist2(t, l, None, [0]))
            Y.append(y[0]); R3.append(r); I.append(np.log(np.divide(*inner(t, l))))
    Y, R3, I = np.array(Y), np.array(R3), np.array(I)
    ev = lambda V: np.array([np.polyval(np.polyfit(R3[:, c], V[:, c], 2), target[c]) for c in range(3)])
    return si, a, ev(Y), ev(I)


def main3():
    tag = '' if not SCAT else '_scatter%.2f' % SCAT
    P = Tee(os.path.join(HERE, 'second_attack%s.out' % tag))
    if SCAT:
        pairs.build([('sim', (i, l), dict(margin=.15)) for i in range(3) for l in range(3)])
    base = run_sky()
    y, r, cov = base['y'], base['r'], base['cov']
    L = sim_lines()
    co = curve_coeffs(L)
    ln = at(co, r)
    if SCAT:
        P('EXTRA SCATTER of %.2f dex between simulated and DESI star mass' % SCAT)
        P(' companion cuts in simulated mass: ' + ' '.join('%.2f' % sim_table(i, 0)['cut'] for i in range(3)))
        for si in range(3):
            P('   %s company of red classes sky %s' % (SAMPLES[si][0], fmt(base['info'][si]['K'][3:])))
            P('   %s company of red classes sim %s' % (SAMPLES[si][0], fmt(L['K'][si, 20:24, 3:].mean(0))))
        P(' IN line ' + fmt(ln[0, 0]) + ' | KIND canonical 2.0 ' + fmt(ln[0, 1]))
        o = judge(y, cov, ln)
        for f in FOOT:
            P(' main test %-9s x %+.2f +- %.2f  x\' %+.2f +- %.2f  chance %.3f  %s' % (f, o[f]['x'], o[f]['err'], o[f]['xp'], o[f]['errp'], o[f]['chance'], o[f]['word']))
        R_ = late_lines()
        for a in AS:
            c, p = chi_line(y, cov, lines_at(R_, a, r), 0)
            P(' late-halo link a %.1f: chi2 of the IN line %.1f chance %.4f' % (a, c, p))
        J = {}
        f_table(P, R_, sky_boots(), [1., 1., 1.], r, 'f as observed', J)
        f_table(P, R_, sky_boots(True), [1., 1., 1.], r, 'f, every pair weighted by 0.8/completeness', J)
        return
    P('ATTACK 1: THE ERRORS')
    yb, rb = patch_boot()
    e0, e1 = np.sqrt(np.diag(cov)), np.std(yb, axis=0, ddof=1)
    P(' errors, hosts redrawn     ' + fmt(e0))
    P(' errors, 64 patches redrawn ' + fmt(e1) + '   mean ratio %.2f' % (e1 / e0).mean())
    cvs = [('hosts redrawn (frozen)', cov), ('patches redrawn', np.cov(yb.T))]
    # noise of the company ratio carried along: residual against the line half way
    for nm, Y_, RB in (('hosts, noise of the ratio carried', base['yb'], base['rb']), ('patches, noise of the ratio carried', yb, rb)):
        u = .3
        d = np.stack([Y_[i] - (u * at(co[0, 0], RB[i]) + (1 - u) * at(co[0, 1], RB[i])) for i in range(len(Y_))])
        cvs.append((nm, np.cov(d.T)))
    for nm, c in cvs:
        o = judge(y, c, ln)
        P(' %-38s ' % nm + ' | '.join('%s x %+.2f +- %.2f x\' %+.2f +- %.2f %s' % (f, o[f]['x'], o[f]['err'], o[f]['xp'], o[f]['errp'], o[f]['word']) for f in FOOT))
    w = 1 / np.diag(cov); w /= w.sum()
    P(' weighted mean offset %+.3f +- %.3f (hosts) +- %.3f (patches); IN line %+.3f' % (y @ w, np.sqrt(w @ cov @ w), np.sqrt(w @ np.cov(yb.T) @ w), ln[0, 0] @ w))
    P(' one class left out at a time, x canonical: ' + ' '.join('%+.2f' % solve(y[k], cov[np.ix_(k, k)], ln[:, :, k], 'canonical', '2.0')[0] for k in [np.arange(9) != i for i in range(9)]))
    P(' one sample left out (near, far, deep), x canonical / alt: ' + '  '.join('%+.2f +- %.2f / %+.2f +- %.2f' % (solve(y[k], cov[np.ix_(k, k)], ln[:, :, k], 'canonical', '2.0')[:2] + solve(y[k], cov[np.ix_(k, k)], ln[:, :, k], 'alt', '2.0')[:2]) for k in [np.arange(9) // 3 != i for i in range(3)]))

    P('\nATTACK 2: WHERE THE COMPANIONS SIT. ln of (share of the net company inside 150 kpc, blue / red of the same star mass)')
    obs, eo = [], []
    for si in range(3):
        t = prep(sky_table(si))
        lab = sky_labels(t)
        wp = pair_weights(si, t)
        N = len(lab)
        rng = np.random.default_rng(12 + si)
        v = [inner(t, lab, w_, wp) for w_ in [None] + [np.bincount(rng.integers(0, N, N), minlength=N).astype(float) for _ in range(200)]]
        x = np.array([np.log(np.maximum(a[0], .01) / a[1]) for a in v])
        obs.append(x[0]); eo.append(x[1:].std(0))
        P('   %s share inside 150 kpc: blue %s  red %s' % (SAMPLES[si][0], fmt(v[0][0]), fmt(v[0][1])))
    obs, eo = np.concatenate(obs), np.concatenate(eo)
    P(' sky   ' + fmt(obs) + '  +- ' + fmt(eo))
    with get_context('spawn').Pool(3) as p:
        R3 = sorted(p.map(innerjob, [(si, r[3 * si:3 * si + 3]) for si in range(3)]), key=lambda q: q[0])
    wi = 1 / eo ** 2
    P(' red share inside 150 kpc in the simulation (a 0): ' + ' | '.join(fmt(o[0.][1]) for _, o, _ in R3) + '; blue ' + ' | '.join(fmt(o[0.][0]) for _, o, _ in R3))
    for a in AS + ['own']:
        m = np.concatenate([np.log(o[a][0] / o[a][1]) for _, o, _ in R3])
        P(' a %s ' % a + fmt(m) + '  mean %+.3f  chi2 %.1f for 9, chance %.3f' % ((m * wi).sum() / wi.sum(), (((obs - m) / eo) ** 2).sum(), chi2d.sf((((obs - m) / eo) ** 2).sum(), 9)))
    P(' sky mean %+.3f +- %.3f' % ((obs * wi).sum() / wi.sum(), wi.sum() ** -.5))

    P('\nATTACK 2b: late halos chosen by recent growth of the halo (rank1 of the catalogue) in place of low concentration')
    R_ = late_lines()
    with get_context('spawn').Pool(4) as p:
        G_ = {(si, a): (u, v) for si, a, u, v in p.imap_unordered(growthjob, [(si, r[3 * si:3 * si + 3], a) for si in range(3) for a in (.3, .6, .8)])}
    for a in (.3, .6, .8):
        line = np.concatenate([G_[(si, a)][0] for si in range(3)])
        m = np.concatenate([G_[(si, a)][1] for si in range(3)])
        Cm = cov + np.cov(lines_at(R_, 0., r)[1:, 0].T)
        c = (y - line) @ np.linalg.solve(Cm, y - line)
        P(' a %.1f  IN line %s  chi2 %.1f chance %.4f | inner share, mean %+.3f chi2 %.1f' % (a, fmt(line), c, chi2d.sf(c, 9), (m * wi).sum() / wi.sum(), (((obs - m) / eo) ** 2).sum()))

    P('\nATTACK 3: LINK HELD BY THE SIMULATION\'S OWN COLOURS (rank of star formation per star mass against halo mass at fixed star mass, and concentration at fixed halo mass; centrals)')
    for si, _, c in R3:
        P('   %s  halo mass (m) %.2f  low concentration (a) %.2f  recent growth %.2f' % (SAMPLES[si][0], -c[0], -c[1], -c[2]))
    P('\nATTACK 4: MISSED NEIGHBOURS, completeness by how crowded the place is (all targets, seven steps of crowding)')
    keep = Q.pair_weights
    for si in range(3):
        t = sky_table(si)
        wp, c, A = crowd_weights(si, t)
        P('   %s share with a redshift, 30-300 kpc, from empty to crowded: %s' % (SAMPLES[si][0], ' '.join('%.2f' % x for x in A[1][:, :3].sum((1, 2)) / A[0][:, :3].sum((1, 2)))))
        P('        mean weight of the companions counted (30-500 kpc): red %.3f  blue %.3f' % tuple(wp[(t['q'][t['h']] == q) & (t['R'] < 500) & (t['m'][t['h']] > 10.6)].mean() for q in (True, False)))
    Q.pair_weights = lambda si, t: crowd_weights(si, t)[0]
    sbc = sky_boots(True)
    Q.pair_weights = keep
    J = {}
    cv, lw = f_table(P, R_, sbc, [1., 1., 1.], r, 'f, weights by crowding', J)
    for f in FOOT:
        P('     N the law needs on red hosts, %s: %.1f (%.1f to %.1f)' % (f, *lw[f][1]))
    for f in FOOT:
        d = []
        for n in NS:
            bm = [np.mean([red_world(R_, a, si, r[3 * si:3 * si + 3])[1][VAR2.index((f, n))] for a in (0., .3, .6)], 0) for si in range(3)]
            d.append(lnratio(sbc, None, [1., 1., 1.], bymass=bm)[0])
        P('     the same at equal STAR MASS instead of equal company, %s: %.1f' % (f, np.exp(np.interp(0, -np.array(d), np.log(NS)))))
    o = [offsets(*x['st']) for x in sbc]
    yy, rr = np.concatenate([x[0][:, 0] for x in o], 1), np.concatenate([x[1] for x in o], 1)
    j = judge(yy[0], np.cov(yy[1:].T), at(co, rr[0]))
    P('   main test with these weights: offsets ' + fmt(yy[0]))
    for f in FOOT:
        P('     %-9s x %+.2f +- %.2f  x\' %+.2f +- %.2f  %s' % (f, j[f]['x'], j[f]['err'], j[f]['xp'], j[f]['errp'], j[f]['word']))
    P('   f if the simulation puts 20 per cent too many / too few companions into a halo of given mass: ' + ' / '.join('%.2f' % np.exp(2 * np.mean([lnratio(sbc, [cv[a][si][0] for si in range(3)], [g] * 3)[0] for a in cv])) for g in (1 / 1.2, 1.2)))
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


if __name__ == '__main__':
    main3()
