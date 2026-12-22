"""WFI2, second program, stage 2: ADDENDUM_A2 (late halos) and ADDENDUM_A3 (the mass red galaxies hold).
Written after second.out was saved. Run: nice -n 10 python3 second_stage2.py"""
from second import *

AS = [0., .3, .6, .8]
NM = 6
NS = [1.15, 2., 3., 4., 6., 8., 11.]
VAR2 = ['IN'] + [(f, n) for f in FOOT for n in NS]
SMALL = [0] + [VAR2.index((f, n)) for f in FOOT for n in (2., 1.15)]      # what the redraws of the box need


def ms_of(a):
    return np.linspace(0, np.sqrt(1 - a * a), NM)


def prep2(t, rmax=300.):
    t = prep(t, rmax)
    s = t['R'] < rmax
    i = t['inhalo'][s]
    ab = np.abs(t['dv'][s])
    b = [np.digitize(ab, EDGES) - 1]
    for f, n in VAR2[1:]:
        sc = np.ones(len(ab))
        sc[i] = np.sqrt(law_mass(n * 10 ** t['m'][t['ph']] + t['mst'][s], t['r3'][s], f) / t['msim'][s])[i]
        b.append(np.digitize(ab * sc, EDGES) - 1)
    t['bins'] = b
    return t


def hist2(t, lab, w, vs):
    w = np.ones(len(lab)) if w is None else w
    good = lab >= 0
    n = np.bincount(lab[good], w[good], NC)
    k = np.bincount(lab[good], (w * t['kin'])[good], NC)
    f = np.bincount(lab[good], (w * t['kfl'])[good], NC)
    pl, pw = lab[t['ph']], w[t['ph']]
    H = np.zeros((len(vs), NC, NB))
    for q, v in enumerate(vs):
        b = t['bins'][v]
        g = (pl >= 0) & (b < NB)
        H[q] = np.bincount(pl[g] * NB + b[g], pw[g], NC * NB).reshape(NC, NB)
    return n, k, f, H


def late_colour(t, share, a, m, seed):
    """blue = high value of -m*halo mass(at fixed star mass) - a*concentration(at fixed halo mass) + noise; satellites keep their own colour"""
    from scipy.special import ndtr
    rng = np.random.default_rng(4242 + seed)
    b = np.clip(((t['m'] - 10.2) / .05).astype(int), 0, 60)
    own = colour(t, share, 0, 0, own=True)
    cen = t['cen']
    out = own.copy()
    hb = np.clip(((np.log10(t['mh'][cen]) - 11) / .1).astype(int), 0, 60)
    gc = gaussrank(t['con'][cen], hb, rng)
    gm = gaussrank(t['mh'][cen], b[cen], rng)
    noise = rng.standard_normal(900000)[t['idx'][cen]]
    lab = -m * gm - a * gc + np.sqrt(max(0., 1 - a * a - m * m)) * noise
    # centrals fill the real share of blue at that star mass once satellites have their own colour
    nb = np.bincount(b, minlength=61)
    fb = np.interp(10.225 + .05 * np.arange(61), *share)
    want = fb * nb - np.bincount(b[~cen], own[~cen], minlength=61)
    fc = np.clip(want / np.maximum(np.bincount(b[cen], minlength=61), 1), 0, 1)
    r = ndtr(gaussrank(-lab, b[cen], rng))
    out[cen] = r < fc[b[cen]]
    return out


def latejob(arg):
    si, a, boots = arg
    t = prep2(load_simsample(si))
    share = blue_share(si)
    labs = [label(t['m'], late_colour(t, share, a, m, 1000 * int(10 * a) + 10 * i + d)) for i, m in enumerate(ms_of(a)) for d in range(NDRAW)]
    out = {}
    for bt in boots:
        w = None if bt == 0 else np.random.default_rng(9000 + bt).poisson(1., 900000)[t['idx']].astype(float)
        vs = list(range(len(VAR2))) if bt == 0 else SMALL
        S = [hist2(t, l, w, vs) for l in labs]
        st = [np.stack([x[i] for x in S]) for i in range(4)]
        y, r, sr, K, co = offsets(*st)
        o = dict(y=y, r=r, K=K, sr=sr, H=st[3][:, :, 3:].sum(-1)[:, 0])
        if bt == 0:      # speeds of the red classes in the worlds where the law, fed by N, moves THEIR companions
            o['srl'] = np.log(fit_width(st[3][:, :, 3:])[0])
            pl = np.stack([x[0] for x in S])
            o['conc'] = np.stack([[np.median(t['con'][l == k]) for k in range(NC)] for l in labs])
            o['mhalo'] = np.stack([[np.median(t['mh'][l == k]) for k in range(NC)] for l in labs])
        out[bt] = o
    return si, a, out


def late_lines():
    fn = os.path.join(CACHE, 'late.npy')
    if not os.path.exists(fn):
        jobs = [(si, a, [int(b) for b in c]) for a in AS for si in range(3) for c in np.array_split(np.arange(NBOOT_SIM + 1), 2)]
        R_ = {}
        with get_context('spawn').Pool(4) as p:
            for si, a, o in p.imap_unordered(latejob, jobs):
                R_.setdefault((a, si), {}).update(o)
        np.save(fn, np.array([R_], dtype=object), allow_pickle=True)
    return np.load(fn, allow_pickle=True)[0]


def lines_at(R_, a, ratio, full=False):
    """quadratics against ln ratio read at the sky's ratio: (boot, var, 9); with full only boot 0, every variant"""
    bs = [0] if full else range(NBOOT_SIM + 1)
    nv = len(VAR2) if full else len(SMALL)
    out = np.empty((len(bs), nv, 9))
    for b in bs:
        for si in range(3):
            o = R_[(a, si)][b]
            y = o['y'] if (full or b) else o['y'][:, SMALL]
            for c in range(3):
                q = np.polyfit(o['r'][:, c], y[:, :, c], 2)
                x = ratio[3 * si + c]
                out[b, :, 3 * si + c] = q[0] * x * x + q[1] * x + q[2]
    return out


def chi_line(y, cov, lines_b, v):
    Cm = cov + np.cov(lines_b[1:, v].T)
    d = y - lines_b[0, v]
    c = d @ np.linalg.solve(Cm, d)
    return c, chi2d.sf(c, 9)


def need_N(y, cov, full, foot):
    """N that the law needs for each class and for all nine; full (var, 9)"""
    lnN = np.log(NS)
    L = full[[VAR2.index((foot, n)) for n in NS]]
    gr = np.linspace(np.log(.3), np.log(12), 800)
    q = [np.polyfit(lnN, L[:, c], 2) for c in range(9)]
    M = np.stack([np.polyval(p, gr) for p in q], 1)
    e = np.sqrt(np.diag(cov))
    one = [(np.exp(np.interp(y[c], M[:, c], gr)), np.exp(np.interp(y[c] - e[c], M[:, c], gr)), np.exp(np.interp(y[c] + e[c], M[:, c], gr))) for c in range(9)]
    Ci = np.linalg.inv(cov)
    c2 = np.array([(y - m) @ Ci @ (y - m) for m in M])
    k = c2.argmin()
    ok = np.where(c2 < c2[k] + 1)[0]
    return one, np.exp(gr[k]), np.exp(gr[ok[0]]), np.exp(gr[ok[-1]]), c2[k]


# ------------------------------------------------------------------ missed neighbours
def kcorr_fit():
    """K correction implied by the catalogue, as a smooth function of redshift and colour"""
    s = load_sky()
    ok = measured(s['flag']) & (s['z'] > .02) & (s['z'] < .35) & (np.abs(s['gr'] - .7) < .45)
    z, g = s['z'][ok], s['gr'][ok]
    dm = 5 * np.log10(dcom(z) * (1 + z) * 1e5) + 5 * np.log10(.7)
    K = s['r'][ok] - s['Mr'][ok] - dm
    X = np.stack([z ** i * g ** j for i in range(4) for j in range(3)], 1)
    c = np.linalg.lstsq(X, K, rcond=None)[0]
    return c, np.std(K - X @ c)


def kval(c, z, g):
    g = np.clip(g, .25, 1.15)
    return sum(c[3 * i + j] * z ** i * g ** j for i in range(4) for j in range(3))


CUTS = ['all targets', 'brighter than the cut', 'star mass above the cut at the host']


def neighbour_counts(si):
    """per host: targets (all / with redshift) in 30-300, 300-500 and the ring, for three ways to choose targets"""
    fn = os.path.join(CACHE, 'nbr_%d.npy' % si)
    if os.path.exists(fn):
        return np.load(fn)
    name, z1, z2, mc = SAMPLES[si]
    s = load_sky()
    t = sky_table(si)
    ms = measured(s['flag'])
    d2r = np.pi / 180
    xyz = np.stack([np.cos(s['dec'] * d2r) * np.cos(s['ra'] * d2r), np.cos(s['dec'] * d2r) * np.sin(s['ra'] * d2r), np.sin(s['dec'] * d2r)], 1)
    tr = cKDTree(xyz)
    kc, _ = kcorr_fit()
    DL = 5 * np.log10(dcom(s['z']) * (1 + s['z']) * 1e5)
    Ko = kval(kc, s['z'], s['gr'])
    # apparent magnitude at which half the galaxies of the cut's mass are brighter, against redshift
    zz = np.linspace(z1, z2, 8)
    rc = np.array([np.median(s['r'][ms & (np.abs(s['z'] - x) < .006) & (np.abs(s['m'] - mc) < .05)]) for x in zz])
    host = t['gid']
    out = np.zeros((len(host), 3, 2, 3))
    DA = dang(s['z'][host]) * 1000
    ed = np.array([30., 300., 500., 700., 1000.])
    for a in range(0, len(host), 3000):
        h = host[a:a + 3000]
        L = tr.query_ball_point(xyz[h], 2 * np.sin(1000. / DA[a:a + 3000] / 2))
        n = np.array([len(x) for x in L])
        i = np.repeat(np.arange(len(h)), n)
        j = np.concatenate([np.asarray(x, int) for x in L])
        sep = 2 * np.arcsin(np.clip(np.linalg.norm(xyz[h[i]] - xyz[j], axis=1) / 2, 0, 1)) * DA[a:a + 3000][i]
        b = np.digitize(sep, ed) - 1
        ok = (j != h[i]) & (b >= 0) & (b != 2) & (b < 4)
        i, j, b = i[ok], j[ok], np.minimum(b[ok], 2)
        zh = s['z'][h[i]]
        # catalogue star mass moved from the galaxy's own (or assigned) redshift to the host's
        mh_ = s['m'][j] + .4 * (5 * np.log10(dcom(zh) * (1 + zh) * 1e5) - DL[j] + kval(kc, zh, s['gr'][j]) - Ko[j])
        sel = [np.ones(len(i), bool), s['r'][j] < np.interp(zh, zz, rc), mh_ > mc]
        for q, x in enumerate(sel):
            for w in (0, 1):
                g = x & (ms[j] if w else True)
                out[a:a + 3000, q, w] += np.bincount(i[g] * 3 + b[g], minlength=3 * len(h)).reshape(-1, 3)
    np.save(fn, out)
    return out


AR = np.array([(300. ** 2 - 30. ** 2), (500. ** 2 - 300. ** 2)]) / (1000. ** 2 - 700. ** 2)


def share_of(c, sel, q, w=None):
    """share with a redshift among the excess: 30-300, 300-500, both"""
    x = (c[sel, q] * (1 if w is None else w[sel][:, None, None])).sum(0)
    ex = x[:, :2] - x[:, 2:3] * AR
    return np.array([ex[1, 0] / ex[0, 0], ex[1, 1] / ex[0, 1], ex[1].sum() / ex[0].sum()])


THETA = np.array([3., 10., 20., 30., 45., 60., 75., 90., 105., 120., 150., 200., 300., 600.])


def background_loss():
    """how much less complete the redshifts are close to ANY galaxy with a redshift (fibres block each other):
    share with a redshift at separation theta round measured galaxies beyond z 0.28, which have nothing to do with the hosts, over the share at 300-600 arcsec"""
    fn = os.path.join(CACHE, 'loss.npy')
    if not os.path.exists(fn):
        s = load_sky()
        ms = measured(s['flag'])
        d2r = np.pi / 180
        xyz = np.stack([np.cos(s['dec'] * d2r) * np.cos(s['ra'] * d2r), np.cos(s['dec'] * d2r) * np.sin(s['ra'] * d2r), np.sin(s['dec'] * d2r)], 1)
        ta, tm = cKDTree(xyz), cKDTree(xyz[ms])
        h = np.random.default_rng(0).choice(np.where(ms & (s['z'] > .28))[0], 150000, replace=False)
        ch = 2 * np.sin(THETA / 3600 * d2r / 2)
        na = np.array([ta.query_ball_point(xyz[h], c, return_length=True).sum() for c in ch], float)
        nm = np.array([tm.query_ball_point(xyz[h], c, return_length=True).sum() for c in ch], float)
        c = np.diff(nm) / np.diff(na)
        np.save(fn, c / c[-1])
    return np.load(fn)


def loss_mean(q, z, r1, r2):
    """area mean of the loss between r1 and r2 kpc for hosts at redshift z"""
    x = np.sqrt(np.linspace(r1 ** 2, r2 ** 2, 40))[None] / (dang(z)[:, None] * 1000) * 180 / np.pi * 3600
    return q[np.clip(np.digitize(x, THETA) - 1, 0, len(q) - 1)].mean(1)


def share_true(c, sel, q, lm, w=None):
    """share_of with the loss of the background near the host taken out first. lm: (host, 3) loss in the three rings"""
    ww = np.ones(sel.sum()) if w is None else w[sel]
    a = (c[sel, q, 0] * ww[:, None]).sum(0)
    m = (c[sel, q, 1] * ww[:, None]).sum(0)
    bg = np.stack([c[sel, q, 1, 2] * ww * AR[i] * lm[sel, i] / lm[sel, 2] for i in (0, 1)], 1).sum(0)
    ea, em = a[:2] - a[2] * AR, m[:2] - bg
    return np.array([em[0] / ea[0], em[1] / ea[1], em.sum() / ea.sum()])


RBN = np.array([30., 100., 200., 300., 500., 700., 1000.])
MBN = np.array([0., 17., 18., 18.5, 19., 19.6])
HBN = np.array([10.2, 10.6, 10.9, 11.2, 12.])


def completeness(si):
    """share with a redshift among ALL targets by separation, brightness, colour and mass of the host"""
    fn = os.path.join(CACHE, 'compl_%d.npy' % si)
    if not os.path.exists(fn):
        s = load_sky()
        t = sky_table(si)
        ms = measured(s['flag'])
        d2r = np.pi / 180
        xyz = np.stack([np.cos(s['dec'] * d2r) * np.cos(s['ra'] * d2r), np.cos(s['dec'] * d2r) * np.sin(s['ra'] * d2r), np.sin(s['dec'] * d2r)], 1)
        tr = cKDTree(xyz)
        sh = (2, len(HBN) - 1, len(RBN) - 1, len(MBN) - 1)
        A = np.zeros((2,) + sh)
        host = t['gid']
        DA = dang(s['z'][host]) * 1000
        hb = np.clip(np.digitize(t['m'], HBN) - 1, 0, 3)
        for a in range(0, len(host), 3000):
            h = host[a:a + 3000]
            L = tr.query_ball_point(xyz[h], 2 * np.sin(1000. / DA[a:a + 3000] / 2))
            i = np.repeat(np.arange(len(h)), [len(x) for x in L])
            j = np.concatenate([np.asarray(x, int) for x in L])
            sep = 2 * np.arcsin(np.clip(np.linalg.norm(xyz[h[i]] - xyz[j], axis=1) / 2, 0, 1)) * DA[a:a + 3000][i]
            ok = (j != h[i]) & (sep > 30) & (sep < 1000)
            i, j, sep = i[ok], j[ok], sep[ok]
            key = np.ravel_multi_index((t['q'][a + i].astype(int), hb[a + i], np.digitize(sep, RBN) - 1, np.clip(np.digitize(s['r'][j], MBN) - 1, 0, 4)), sh)
            A[0] += np.bincount(key, minlength=np.prod(sh)).reshape(sh)
            A[1] += np.bincount(key[ms[j]], minlength=np.prod(sh)).reshape(sh)
        np.save(fn, A)
    A = np.load(fn)
    return (A[1] + 4 * .8) / (A[0] + 4)


def pair_weights(si, t):
    """0.8 / completeness for every pair: brings every companion to the simulation's 80 per cent"""
    s = load_sky()
    c = completeness(si)
    hb = np.clip(np.digitize(t['m'], HBN) - 1, 0, 3)
    return .8 / c[t['q'][t['h']].astype(int), hb[t['h']], np.clip(np.digitize(t['R'], RBN) - 1, 0, 5), np.clip(np.digitize(s['r'][t['c']], MBN) - 1, 0, 4)]


def sim_share(si):
    """the same quantity in the simulation, for the same host selection (random 80 per cent)"""
    fn = os.path.join(CACHE, 'simshare_%d.npy' % si)
    if os.path.exists(fn):
        return np.load(fn)
    c = load_sim()
    lm, cut = star_map(si)
    kp = 1000. * ASIM / HSIM
    tot = np.zeros((2, 3))
    for los in range(3):
        t = sim_table(si, los)
        ax = [k for k in range(3) if k != los]
        xy = c['pos'][:, ax].astype(float) % BOX
        ms = np.random.default_rng(1000 + los).random(len(c)) < .8
        g = np.where(lm > SAMPLES[si][3])[0]
        h = t['idx'][(t['m'] > 10.3) & (t['m'] < 11.7)]
        for w, gg in enumerate((g, g[ms[g]])):
            tr = cKDTree(xy[gg], boxsize=BOX)
            n = np.array([tr.query_ball_point(xy[h], r / kp, return_length=True).sum() for r in (30, 300, 500, 700, 1000)], float)
            tot[w] += [n[1] - n[0], n[2] - n[1], n[4] - n[3]]
    ex = tot[:, :2] - tot[:, 2:3] * AR
    r = np.array([ex[1, 0] / ex[0, 0], ex[1, 1] / ex[0, 1], ex[1].sum() / ex[0].sum()])
    np.save(fn, r)
    return r


# ------------------------------------------------------------------ the red curve against the simulation
def red_world(R_, a, si, target):
    """draw-averaged K and ln speed (IN and every law world) of the simulated red classes at the halo link nearest to the sky's company ratio"""
    o = R_[(a, si)][0]
    r = o['r'].reshape(NM, NDRAW, 3).mean(1)
    k = np.abs((r - target).mean(1)).argmin()
    sl = slice(k * NDRAW, k * NDRAW + NDRAW)
    return o['K'][sl, 3:].mean(0), o['srl'][sl].mean(0), o['H'][sl].mean(0), ms_of(a)[k]


def red_curve(K, ls, w):
    u = (K > .02) & np.isfinite(ls)
    return np.polyfit(np.log(K[u]), ls[u], 2, w=np.sqrt(w[u]))


def wstats(t, lab, w=None):
    """stats for the sky with a weight on every pair"""
    w = np.ones(len(lab)) if w is None else w
    g = lab >= 0
    n = np.bincount(lab[g], w[g], NC)
    pl, pw = lab[t['h']], w[t['h']] * t['wp']
    a, b, c = (pl >= 0) & (t['R'] < 500), (pl >= 0) & (t['R'] > 700), (pl >= 0) & (t['R'] < 300)
    k = np.bincount(pl[a], pw[a], NC)
    f = np.bincount(pl[b], pw[b], NC) * RING
    H = np.bincount(pl[c] * NB + np.digitize(np.abs(t['dv'][c]), EDGES) - 1, pw[c], NC * NB).reshape(1, NC, NB)
    return n, k, f, H


def sky_boots(weighted=False):
    """red classes on the sky and in 300 redraws: K, ln speed, pairs per sample"""
    out = []
    for si in range(3):
        t = prep(sky_table(si))
        lab = sky_labels(t)
        stats = globals()['wstats'] if weighted else globals()['stats']
        if weighted:
            t['wp'] = pair_weights(si, t)
        N = len(lab)
        rng = np.random.default_rng(5 + si)
        S = [stats(t, lab)] + [stats(t, lab, np.bincount(rng.integers(0, N, N), minlength=N).astype(float)) for _ in range(NBOOT_SKY)]
        st = [np.stack([x[i] for x in S]) for i in range(4)]
        out.append(dict(K=company(*st[:3]), ls=np.log(fit_width(st[3][:, 0])[0]), p=st[3][:, 0].sum(-1), st=st))
    return out


def lnratio(sb, curves, corr, joined=(0, 1, 2), bymass=None):
    """pair-weighted mean of ln(speed on the sky / simulated curve at the same company), for the sky and each redraw"""
    num = den = 0
    for si in joined:
        K = sb[si]['K'][:, 3:] / corr[si]
        ls, p = sb[si]['ls'][:, 3:], sb[si]['p'][:, 3:]
        u = (sb[si]['K'][0, 3:] > .02)
        ref = np.polyval(curves[si], np.log(np.maximum(K, .005))) if bymass is None else bymass[si][None]
        d = np.where(np.isfinite(ls), ls - ref, 0.)
        w = np.where(np.isfinite(ls), p, 0.) * u
        num = num + (w * d).sum(1)
        den = den + w.sum(1)
    return num / den


def f_table(P, R_, sb, corr, target, name, J):
    """f with errors for each sample and joined"""
    cv = {}
    for a in (0., .3, .6):
        cv[a] = []
        for si in range(3):
            K, ls, w, m = red_world(R_, a, si, target[3 * si:3 * si + 3])
            cv[a].append([red_curve(K, ls[v], w) for v in range(len(VAR2))])
    res = {}
    for lab, js in (('near', (0,)), ('far', (1,)), ('deep', (2,)), ('joined', (0, 1, 2))):
        x = np.stack([lnratio(sb, [cv[a][si][0] for si in range(3)], corr, js) for a in (0., .3, .6)])
        mid, half = x[:, 0].mean(), np.ptp(x[:, 0]) / 2
        se = np.hypot(x[0, 1:].std(ddof=1), half)
        f = np.exp(2 * mid)
        ef = f * 2 * se
        res[lab] = (f, ef, np.hypot(ef, .05 * f))
    f, e, e5 = res['joined']
    wd = 'CANNOT TELL' if e5 > .15 else ('RED GALAXIES HOLD WHAT FELL IN' if abs(f - 1) < 2 * e5 else ('RED GALAXIES HOLD LESS' if f < 1 else 'RED GALAXIES HOLD MORE'))
    P('  %-58s near %.2f +- %.2f  far %.2f +- %.2f  deep %.2f +- %.2f  joined %.2f +- %.2f (with 5%% %.2f)  %s' % (name, *res['near'][:2], *res['far'][:2], *res['deep'][:2], f, e, e5, wd))
    J.setdefault('f', {})[name] = {k: list(v) for k, v in res.items()}
    lw = {}
    for foot in FOOT:
        d = np.array([np.mean([lnratio(sb, [cv[a][si][VAR2.index((foot, n))] for si in range(3)], corr)[0] for a in (0., .3, .6)]) for n in NS])
        es = lnratio(sb, [cv[0.][si][VAR2.index((foot, 3.))] for si in range(3)], corr)[1:].std()
        ln = np.log(NS)
        Nn = [np.exp(np.interp(-q, -(d), ln)) if d[0] > q > d[-1] else np.nan for q in (0, es, -es)]
        lw[foot] = (np.exp(2 * d), Nn)
    return cv, lw


def main2():
    P = Tee(os.path.join(HERE, 'second_stage2.out'))
    J = {}
    base = run_sky()
    y, r, cov = base['y'], base['r'], base['cov']
    R_ = late_lines()
    P('A2. LATE HALOS: blue = light halo (m) and low concentration (a). chi-square of the IN line itself, nine offsets')
    ex = None
    for a in AS:
        lb = lines_at(R_, a, r)
        full = lines_at(R_, a, r, True)[0]
        c, p = chi_line(y, cov, lb, 0)
        J.setdefault('a2', {})[a] = dict(chi2=c, p=p, IN=lb[0, 0].tolist())
        P(' a %.1f  IN line %s  chi2 %.1f chance %.4f  mean offset of the line %+.3f' % (a, fmt(lb[0, 0]), c, p, lb[0, 0] @ (1 / np.diag(cov)) / (1 / np.diag(cov)).sum()))
        for f in FOOT:
            lv = lb[:, [0, 1, 2, 3, 4]]
            o = judge(y, cov, lv)[f]
            ck, pk = chi_line(y, cov, lb, 1 if f == 'canonical' else 3)
            P('        %-9s x %+.2f +- %.2f  x\' %+.2f +- %.2f  %s;  law line N 2.0 itself: chi2 %.1f chance %.4f' % (f, o['x'], o['err'], o['xp'], o['errp'], o['word'], ck, pk))
        rr = np.concatenate([R_[(a, si)][0]['r'] for si in range(3)], 1)
        P('        ln ratio reached %s to %s' % (fmt(rr.min(0), 2), fmt(rr.max(0), 2)))
    c0 = J['a2'][0.]['chi2']
    best = min(J['a2'].values(), key=lambda q: q['chi2'])
    w2 = 'LATE HALOS EXPLAIN IT' if any(q['p'] >= .05 for q in J['a2'].values()) else ('LATE HALOS HELP BUT FALL SHORT' if c0 - best['chi2'] > 9 else 'LATE HALOS DO NOT HELP')
    P(' the data: ' + fmt(y))
    P(' WORD: ' + w2)
    J['a2_word'] = w2
    for a in (0., .6):
        full = lines_at(R_, a, r, True)[0]
        for f in FOOT:
            one, N, lo, hi, c2 = need_N(y, cov, full, f)
            P(' N the law needs, a %.1f %-9s all nine %.2f (%.2f to %.2f, chi2 %.1f for 8) | by class %s' % (a, f, N, lo, hi, c2, '  '.join('%.1f (%.1f-%.1f)' % q for q in one)))
            J.setdefault('N', {})['%s_%.1f' % (f, a)] = [N, lo, hi, c2]

    P('\nA3. MISSED NEIGHBOURS: share with a redshift among the excess of targets, 30-300 / 300-500 / 30-500 kpc')
    s = load_sky()
    ms = measured(s['flag'])
    corr = {}
    for q, nm in enumerate(CUTS):
        P(' %s' % nm)
        for col in ('red', 'blue'):
            for si in range(3):
                t = sky_table(si)
                c = neighbour_counts(si)
                sel = (t['q'] if col == 'red' else ~t['q']) & (t['m'] > (10.3 if col == 'red' else 10.6)) & (t['m'] < 11.7)
                v = share_of(c, sel, q)
                rng = np.random.default_rng(1)
                e = np.std([share_of(c, sel, q, rng.poisson(1., len(sel)).astype(float)) for _ in range(100)], axis=0)
                corr[(q, col, si)] = v
                P('   %-4s %-4s  %.3f +- %.3f   %.3f +- %.3f   %.3f +- %.3f' % (SAMPLES[si][0], col, v[0], e[0], v[1], e[1], v[2], e[2]))
    q_ = background_loss()
    P(' share round measured galaxies that have nothing to do with the hosts (z > 0.28), relative to far from them, at %s arcsec: %s' % (' '.join('%.0f' % x for x in THETA), ' '.join('%.2f' % x for x in q_)))
    P(' SHARE AGAIN, with that loss taken out of the background first')
    for q, nm in enumerate(CUTS):
        P(' %s' % nm)
        for col in ('red', 'blue'):
            for si in range(3):
                t = sky_table(si)
                c = neighbour_counts(si)
                sel = (t['q'] if col == 'red' else ~t['q']) & (t['m'] > (10.3 if col == 'red' else 10.6)) & (t['m'] < 11.7)
                lm = np.stack([loss_mean(q_, t['z'], *x) for x in ((30, 300), (300, 500), (700, 1000))], 1)
                v = share_true(c, sel, q, lm)
                rng = np.random.default_rng(1)
                e = np.std([share_true(c, sel, q, lm, rng.poisson(1., len(sel)).astype(float)) for _ in range(100)], axis=0)
                corr[(q + 3, col, si)] = v
                P('   %-4s %-4s  %.3f +- %.3f   %.3f +- %.3f   %.3f +- %.3f' % (SAMPLES[si][0], col, v[0], e[0], v[1], e[1], v[2], e[2]))
    P(' MEAN WEIGHT 0.8/completeness of the companions actually counted (completeness of all targets at the same separation and brightness), 30-300 / 30-500 / ring')
    for si in range(3):
        t = sky_table(si)
        wp = pair_weights(si, t)
        for col in (True, False):
            g = (t['q'][t['h']] == col) & (t['m'][t['h']] > 10.3)
            P('   %-4s %-4s %.3f %.3f %.3f' % (SAMPLES[si][0], 'red' if col else 'blue', *[wp[g & (t['R'] > a) & (t['R'] < b)].mean() for a, b in ((30, 300), (30, 500), (700, 1000))]))
    fm = [float(ms[(s['z'] > z1) & (s['z'] < z2) & (s['m'] > mc)].mean()) for _, z1, z2, mc in SAMPLES]
    ss = [sim_share(si) for si in range(3)]
    P(' all targets with a redshift: %.3f; above the companion cut in each sample (own or assigned redshift): %s' % (ms.mean(), ' '.join('%.3f' % x for x in fm)))
    P(' the same share in the simulation after the same host selection: ' + ' | '.join(' '.join('%.3f' % x for x in q) for q in ss))
    J['shares'] = {'%s|%s|%s' % ((CUTS + ['loss out, ' + x for x in CUTS])[q], c, SAMPLES[i][0]): v.tolist() for (q, c, i), v in corr.items()}

    P('\nA3. MASS FRACTION f OF THE RED GALAXIES (speed on the sky against the simulated red curve at the same company)')
    sb = sky_boots()
    vers = [('as observed', [1., 1., 1.])]
    vers += [('put back, ' + CUTS[q] + ', share/0.804', [corr[(q, 'red', i)][2] / .804 for i in range(3)]) for q in range(3)]
    vers += [('loss out first, ' + CUTS[q] + ', share/0.804', [corr[(q + 3, 'red', i)][2] / .804 for i in range(3)]) for q in range(3)]
    vers += [('loss out first, star mass, share/simulated', [corr[(5, 'red', i)][2] / ss[i][2] for i in range(3)])]
    vers += [('every pair weighted by 0.8/completeness', None)]
    sbw = sky_boots(True)
    for nm, cr in vers:
        cv, lw = f_table(P, R_, sb if cr else sbw, cr or [1., 1., 1.], r, nm, J)
        for foot in FOOT:
            P('       law on red hosts, %-9s (speed ratio)^2 sky/law for N %s: %s ; N needed %s' % (foot, NS, ' '.join('%.2f' % x for x in lw[foot][0]), '%.1f (%.1f to %.1f)' % tuple(lw[foot][1]) if lw[foot][1][0] < 11 else 'above 11'))
    # by star mass instead of company
    bm = [np.mean([red_world(R_, a, si, r[3 * si:3 * si + 3])[1][0] for a in (0., .3, .6)], 0) for si in range(3)]
    x = lnratio(sb, None, [1, 1, 1], bymass=bm)
    P('  the same at equal STAR MASS instead of equal company: joined f %.2f +- %.2f' % (np.exp(2 * x[0]), np.exp(2 * x[0]) * 2 * x[1:].std()))
    J['f_bymass'] = [float(np.exp(2 * x[0])), float(np.exp(2 * x[0]) * 2 * x[1:].std())]
    P('  halo link used (m) for a 0, .3, .6: ' + ' | '.join(' '.join('%.2f' % red_world(R_, a, si, r[3 * si:3 * si + 3])[3] for si in range(3)) for a in (0., .3, .6)))

    P('\nTHE MAIN TEST WITH MISSED NEIGHBOURS PUT BACK (company of each colour divided by its own share)')
    L = sim_lines()
    co = curve_coeffs(L)
    P(' (the deep blue share cannot be measured, errors above 0.1: the red share is used for both colours in the deep sample)')
    CU = CUTS + ['loss out first, ' + x for x in CUTS] + ['every pair weighted']
    for q in range(7):
        st = [[x.copy() for x in b['st']] for b in (sbw if q == 6 else sb)]
        for si in range(3):
            for col, k in (('blue', slice(0, 3)), ('red', slice(3, NC))):
                g = corr[(q, 'red' if si == 2 else col, si)][2] / .804 if q < 6 else 1.
                net = (st[si][1][:, k] - st[si][2][:, k]) / g
                st[si][1][:, k] = net + st[si][2][:, k]
        o = [offsets(*x) for x in st]
        yy = np.concatenate([x[0][:, 0] for x in o], 1)
        rr = np.concatenate([x[1] for x in o], 1)
        j = judge(yy[0], np.cov(yy[1:].T), at(co, rr[0]))
        P(' %-52s offsets %s' % (CU[q], fmt(yy[0])))
        cl = [chi_line(yy[0], np.cov(yy[1:].T), lines_at(R_, a, rr[0]), 0) for a in AS]
        P('     chance of the IN line itself for late-halo link a 0, .3, .6, .8: ' + ' '.join('%.4f' % x[1] for x in cl))
        for f in FOOT:
            P('     %-9s x %+.2f +- %.2f  x\' %+.2f +- %.2f  chance %.3f  %s' % (f, j[f]['x'], j[f]['err'], j[f]['xp'], j[f]['errp'], j[f]['chance'], j[f]['word']))
        J.setdefault('main_put_back', {})[CU[q]] = j
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
    json.dump(J, open(os.path.join(HERE, 'second_stage2.json'), 'w'), indent=1, default=float)


if __name__ == '__main__':
    main2()
