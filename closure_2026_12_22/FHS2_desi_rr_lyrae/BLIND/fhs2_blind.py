"""FHS2, blind and independent repeat. Written from the frozen criteria (FHS2 and FHS1 sections 4 to 6) and amendment A1, without opening the
main run's program or any of its results. Information only.

Run (one thread): python3 -I fhs2_blind.py PART [options]
  known              the model field, my own integral, and the facts the amendment rests on
  chi                the scale of the DR4 proper-motion errors, from RR Lyrae inside satellites
  mocks A B f        made-up catalogues number A to B-1 at the real positions with the real errors and true speed ratio f
  gather             collects the mocks
  real               the stars, once: three pulls, whole sky, north, south; variants
  collect            writes fhs2_blind.out and fhs2_blind.json
"""
import importlib.util
import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    sp = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


S = _load('stars_blind')
E = _load('engine_blind')
FIELD = os.path.join(S.FHS1, 'fhs1_field.json')
PARTS = os.path.join(HERE, 'parts')
MOCK_CHI = 1.05
TRUTH = np.array([1.0, 0.3, 0.0, -17.0, -31.0, -20.0, -10.0, MOCK_CHI, 0.01, 0.01])
ALPHA, ALO, AHI = 4.4, 3.9, 4.9
DISTERR = 0.05
VESC = 533.0


def save(name, obj):
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, name + '.json'), 'w') as fh:
        json.dump(obj, fh, indent=1, default=lambda x: x.tolist() if hasattr(x, 'tolist') else str(x))


def read(name):
    with open(os.path.join(PARTS, name + '.json')) as fh:
        return json.load(fh)


# ================================================================ the graded stars
KEEP = ('ra', 'dec', 'dist', 'r', 'l', 'b', 'vgsr', 'ev', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'haspm', 'g', 'ruwe')


def rv_stars(window=(80.0, 120.0), band=15.0, without=(), rl_shift=44.0, rl_rot=0.0, confirmed=True, rl_first=False, dr_score=None, dr_std=None,
             paper_dist=False, motions='all', drop_fast=True, vmax=400.0, notes=None, fast_n=3.0):
    lists = {'BHB': S.list_bhb(), 'KG': S.list_kg(), 'DR': S.list_dr(paper_dist), 'RL': S.list_rl(rl_shift, confirmed)}
    if rl_rot:
        o = lists['RL']
        o['vgsr'] = o['vgsr'] + rl_rot * S.local_axes(o['ra'], o['dec'])[:, 0, 1]
    if dr_score is not None:
        lists['DR'] = S.cut(lists['DR'], lists['DR']['score'] > dr_score)
    if dr_std is not None:
        lists['DR'] = S.cut(lists['DR'], ~(lists['DR']['vstd'] > dr_std))
    order = ['BHB', 'KG', 'RL', 'DR'] if rl_first else ['BHB', 'KG', 'DR', 'RL']
    got, all_seen = [], []
    note = {} if notes is None else notes
    for k in order:
        if k in without:
            continue
        o = S.add_place(lists[k])
        w = (o['r'] >= window[0]) & (o['r'] < window[1]) & S.sky_ok(o['ra'], o['dec'], band)
        n0 = int(w.sum())
        w &= np.abs(o['vgsr']) <= vmax
        o = S.attach_gaia(S.cut(o, w))
        n1 = len(o['ra'])
        if got:                                                   # one entry per star: the earlier list keeps it
            ra, dec = np.concatenate([g['ra'] for g in all_seen]), np.concatenate([g['dec'] for g in all_seen])
            j, _ = S.sphere_match(o['ra'], o['dec'], ra, dec, 2.0)
            o = S.cut(o, j < 0)
        all_seen.append(o)
        n2 = len(o['ra'])
        if drop_fast and n2:
            sp, es = S.side_speed(o)
            z = np.where(o['haspm'], (sp - VESC) / es, -np.inf)
            o = S.cut(o, ~(z > fast_n))
        if motions == 'none' and k != 'BHB':
            o['haspm'] = np.zeros(len(o['ra']), bool)
        note[k] = dict(in_window=n0, speed_ok=n1, once=n2, kept=len(o['ra']), with_motion=int(o['haspm'].sum()), north=int((o['b'] > 0).sum()))
        got.append(dict({q: o[q] for q in KEEP}, list=np.array([k] * len(o['ra']))))
    out = {q: np.concatenate([g[q] for g in got]) for q in KEEP + ('list',)}
    seen = {q: np.concatenate([g[q] for g in all_seen]) for q in ('ra', 'dec')}
    return out, seen


def pm_stars(seen=None, window=(80.0, 120.0), band=15.0, scale=1.0, source=None):
    p = S.list_pm()
    p['dist'] = p['dist'] * scale
    S.add_place(p)
    w = (p['r'] >= window[0]) & (p['r'] < window[1]) & S.sky_ok(p['ra'], p['dec'], band)
    if source is not None:
        w &= p['src'] == source
    p = S.cut(p, w)
    if seen is not None and len(seen['ra']):
        j, _ = S.sphere_match(p['ra'], p['dec'], seen['ra'], seen['dec'], 2.0)
        p = S.cut(p, j < 0)
    return p


def geometry(o, dist=None):
    """for every star: radius, the outward direction and the design of the mean in the axes (away from the Sun, east, north)"""
    ax = S.local_axes(o['ra'], o['dec'])
    x = S.position(o['ra'], o['dec'], o['dist'] if dist is None else dist)
    r = np.sqrt((x ** 2).sum(1))
    rh = x / r[:, None]
    cyl = np.hypot(x[:, 0], x[:, 1])
    ph = np.stack([x[:, 1] / cyl, -x[:, 0] / cyl, np.zeros(len(r))], axis=1)       # along the disc's rotation
    q = np.einsum('nij,nj->ni', ax, rh)
    A = np.concatenate([ax, q[:, :, None], np.einsum('nij,nj->ni', ax, ph)[:, :, None]], axis=2)
    return r, q, A, ax


def pm_cov(o):
    """proper-motion covariance in (km/s)^2 at the listed distance"""
    k2 = (S.KMAS * o['dist']) ** 2
    a, b = o['pmra_error'], o['pmdec_error']
    c = np.empty((len(a), 2, 2))
    c[:, 0, 0], c[:, 1, 1] = k2 * a * a, k2 * b * b
    c[:, 0, 1] = c[:, 1, 0] = k2 * a * b * o['pmra_pmdec_corr']
    return c


def make_groups(rv, pm, field, alpha=ALPHA, steep=None, mix=True, disterr=DISTERR, extra_pm=0.0):
    """three groups: radial speed only (1 number), radial speed and motion (3), motion only (2)"""
    out = []
    if rv is not None and len(rv['ra']):
        r, q, A, ax = geometry(rv)
        k = S.KMAS * rv['dist']
        hel = np.stack([k * rv['pmra'], k * rv['pmdec']], axis=1)
        sun = np.einsum('nij,j->ni', ax, S.VSUN)
        m = np.asarray(rv['haspm'], bool)
        i1, i3 = np.where(~m)[0], np.where(m)[0]
        if len(i1):
            n = len(i1)
            out.append(E.Group(rv['vgsr'][i1][:, None], A[i1][:, :1], q[i1][:, :1], np.zeros((n, 1, 1)), (rv['ev'][i1] ** 2)[:, None, None],
                               E.SpreadTable(field, r[i1], alpha, steep), tag=i1))
        if len(i3):
            n = len(i3)
            y = np.concatenate([rv['vgsr'][i3][:, None], hel[i3] + sun[i3][:, 1:]], axis=1)
            M = np.zeros((n, 3, 3))
            M[:, 1:, 1:] = pm_cov({q_: rv[q_][i3] for q_ in ('dist', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr')}) + extra_pm ** 2 * np.eye(2)
            K = np.zeros((n, 3, 3))
            K[:, 0, 0] = rv['ev'][i3] ** 2
            K[:, 1:, 1:] = disterr ** 2 * hel[i3][:, :, None] * hel[i3][:, None, :]
            out.append(E.Group(y, A[i3], q[i3], M, K, E.SpreadTable(field, r[i3], alpha, steep), tag=i3))
    if pm is not None and len(pm['ra']):
        r, q, A, ax = geometry(pm)
        k = S.KMAS * pm['dist']
        hel = np.stack([k * pm['pmra'], k * pm['pmdec']], axis=1)
        sun = np.einsum('nij,j->ni', ax, S.VSUN)[:, 1:]
        K = disterr ** 2 * hel[:, :, None] * hel[:, None, :]
        out.append(E.Group(hel + sun, A[:, 1:], q[:, 1:], pm_cov(pm) + extra_pm ** 2 * np.eye(2), K, E.SpreadTable(field, r, alpha, steep), mix=mix,
                           yhel=hel, tag=np.arange(len(r))))
    return out


def solve(rv, pm, field, prior, alpha=ALPHA, steep=None, mix=True, hold=None, error=True, slopes=True, **kw):
    f = E.Fit(make_groups(rv, pm, field, alpha, steep, mix, **kw), prior, hold)
    f.best()
    out = dict(f=float(f.th[0]), th=f.th.tolist(), lnL=float(f.top), tries=f.tries)
    if error:
        s, lo, hi = f.error()
        out.update(f=float(f.th[0]), th=f.th.tolist(), lnL=float(f.top), stat=float(s), lo=float(lo), hi=float(hi))
    if slopes:
        g = []
        for a in (ALO, AHI):
            h = E.Fit(make_groups(rv, pm, field, a, steep, mix, **kw), prior, hold)
            h.best([f.th, E.START])
            g.append(float(h.th[0]))
        out.update(f_lo=g[0], f_hi=g[1], slope=abs(g[1] - g[0]) / 2)
    return out


def pick(o, m):
    return S.cut(o, np.asarray(m, bool))


def word(z):
    a = abs(z)
    side = 'COLD' if z < 0 else 'HOT'
    return 'PASSES' if a <= 2 else ('LEANS ' + side if a <= 3 else 'FAILS ' + side)


# ================================================================ parts
def part_known():
    out = {}
    d = json.load(open(FIELD))
    r = np.array(d['r_kpc'])
    msun, G = 1.98841e30, 6.67430e-11
    for k, a0 in (('B_canonical', 9.36e-11), ('B_alt', 1.13e-10)):
        g = np.array(d['g'][k])
        m = g ** 2 / (a0 + g) * (r * E.KPC_M) ** 2 / G / msun
        i = np.searchsorted(r, [60, 80, 99.3])
        F = E.load_field(FIELD, k)
        out['field_' + k] = dict(mass_1e10=(m[i] / 1e10).tolist(), vc=[float(F.vc(x)) for x in (80, 90, 100, 120)])
        print('%-12s ordinary mass inside 60, 80, 99.3 kpc from g^2/(a0+g): %s e10 Msun; circular speed 80, 90, 100, 120 kpc: %s' % (
            k, ' '.join('%.3f' % (q / 1e10) for q in m[i]), ' '.join('%.1f' % F.vc(x) for x in (80, 90, 100, 120))))
    # K3 of FHS1: RAW1's BHB stars at 55 to 80 kpc (no circles there), spread of the radial speeds about their mean
    b = S.add_place(S.list_bhb())
    w = (b['r'] >= 55) & (b['r'] < 80) & (np.abs(S.sgr_latitude(b['ra'], b['dec'])) >= 15) & (np.abs(b['vgsr']) <= 400)
    v, e = b['vgsr'][w], b['ev'][w]
    from scipy.optimize import minimize
    fun = lambda p: 0.5 * np.sum((v - p[0]) ** 2 / (p[1] ** 2 + e ** 2) + np.log(p[1] ** 2 + e ** 2))
    t = minimize(fun, [0, 90], method='Nelder-Mead').x
    out['bhb_55_80'] = dict(n=int(w.sum()), spread=float(abs(t[1])), mean=float(t[0]))
    print('BHB 55 to 80 kpc: %d stars, spread %.1f km/s, mean %.1f (record: 125 stars, 95.3 +- 0.5)' % (w.sum(), abs(t[1]), t[0]))

    # DESI against standard speeds of systems
    t = S.desi_rr_table()
    dm, hit, _ = S.desi_rr_modulus(t)
    ev = 0.5 * (t['v0_84'] - t['v0_16'])
    names, cnt = np.unique(t['name'], return_counts=True)
    out['systems'] = {}
    print('systems named in DESI\'s RR Lyrae table:', {n: int(c) for n, c in zip(names, cnt) if n})
    m = (t['name'] == 'draco_1') & np.isfinite(t['v0_50']) & (ev > 0)
    v, e = t['v0_50'][m], ev[m]
    for tag, extra in (('errors as printed', 0.0), ('plus 9 km/s of Draco\'s own spread', 9.1)):
        wt = 1 / (e ** 2 + extra ** 2)
        mu, em = np.sum(wt * v) / wt.sum(), wt.sum() ** -0.5
        chi2 = np.sum(wt * (v - mu) ** 2)
        out['draco_' + ('plain' if extra == 0 else 'spread')] = dict(n=int(m.sum()), mean=float(mu), err=float(em), chi2=float(chi2))
        print('Draco (%s): %d stars, mean speed %.2f +- %.2f, chi2 %.1f, minus (-291): %+.2f' % (tag, m.sum(), mu, em, chi2, mu + 291))
    print('   median of the plain speeds %.1f; median distance by rule 1 %.1f kpc (%d of %d with a PS1 distance)' % (np.median(v), np.median(10 ** (dm[m] / 5 - 2)), hit[m].sum(), m.sum()))
    out['draco_median'] = float(np.median(v))
    out['draco_dist'] = float(np.median(10 ** (dm[m] / 5 - 2)))

    # globular clusters with well known mean speeds (heliocentric, from the standard compilation), as a second yardstick
    std = {'NGC_2419': -21.1, 'NGC_4147': 179.4, 'NGC_5024_M_53': -63.0, 'NGC_5053': 42.6, 'NGC_5466': 106.8, 'NGC_5634': -16.1, 'NGC_5904_M_5': 53.7,
           'NGC_6341_M_92': -120.6, 'Pal_5': -58.6}
    dv, de, dn = [], [], []
    for nm, vs in std.items():
        q = np.where((t['name'] == nm) & np.isfinite(t['v0_50']) & (ev > 0))[0]
        dv += (t['v0_50'][q] - vs).tolist()
        de += ev[q].tolist()
        dn += [nm] * len(q)
    dv, de = np.array(dv), np.hypot(np.array(de), 5.0)
    print('globular clusters: %d stars, differences from the standard speeds: %s' % (len(dv), ' '.join('%s %+.0f' % (a, b) for a, b in zip(dn, dv))))
    for tag, c in (('all', 1e9), ('within 40 km/s', 40.0)):
        q = np.abs(dv) < c
        w = 1 / de[q] ** 2
        print('   %s: %d stars, weighted mean %+.1f +- %.1f, median %+.1f' % (tag, q.sum(), np.sum(w * dv[q]) / w.sum(), w.sum() ** -0.5, np.median(dv[q])))
        out['clusters_' + tag.replace(' ', '_').replace('/', '')] = [int(q.sum()), float(np.sum(w * dv[q]) / w.sum()), float(w.sum() ** -0.5)]

    # Keck against DESI: same stars
    k = S.add_place(S.list_rl(0.0, False))
    a = S.local_axes(t['ra'], t['dec'])
    vg = t['v0_50'] + S.dot(a[:, 0], S.VSUN)
    j, sep = S.sphere_match(k['ra'], k['dec'], t['ra'], t['dec'], 2.0)
    i = np.where((j >= 0) & np.isfinite(vg[np.maximum(j, 0)]))[0]
    jj = j[i]
    dv, de = k['vgsr'][i] - vg[jj], np.hypot(k['ev'][i], ev[jj])
    wt = 1 / de ** 2
    mu, em = np.sum(wt * dv) / wt.sum(), wt.sum() ** -0.5
    chi2 = np.sum(wt * (dv - mu) ** 2)
    out['keck_desi'] = dict(n=len(i), mean=float(mu), err=float(em), chi2=float(chi2), plain_mean=float(dv.mean()), plain_err=float(dv.std(ddof=1) / np.sqrt(len(i))),
                            median=float(np.median(dv)), diffs=dv.tolist(), errs=de.tolist(), names=[str(q) for q in t['name'][jj]])
    print('Keck minus DESI, the same %d stars: weighted mean %.1f +- %.1f, chi2 %.1f for %d; plain mean %.1f +- %.1f; median %.1f' % (
        len(i), mu, em, chi2, len(i) - 1, dv.mean(), dv.std(ddof=1) / np.sqrt(len(i)), np.median(dv)))
    for q, s in sorted(zip(i, range(len(i)))):
        print('   l %6.1f b %5.1f  Keck dist %5.1f, DESI dist %5.1f, difference %+6.1f +- %.1f, Keck quality %s' % (
            k['l'][q], k['b'][q], k['dist'][q], 10 ** (dm[jj[s]] / 5 - 2), dv[s], de[s], k['qual'][q]))
    inn = k['r'][i] < 80
    wt2 = wt[inn]
    print('   the %d inside 80 kpc: %.1f +- %.1f' % (inn.sum(), np.sum(wt2 * dv[inn]) / wt2.sum(), wt2.sum() ** -0.5))
    out['keck_desi_in80'] = [float(np.sum(wt2 * dv[inn]) / wt2.sum()), float(wt2.sum() ** -0.5), int(inn.sum())]
    # is it the Sun's motion? fit a constant alone, and a constant plus a change of the solar velocity
    n = S.local_axes(k['ra'][i], k['dec'][i])[:, 0]
    for tag, X in (('constant only', np.ones((len(i), 1))), ('solar motion change only', n), ('constant plus rotation speed', np.column_stack([np.ones(len(i)), n[:, 1]]))):
        W = X / de[:, None]
        p, *_ = np.linalg.lstsq(W, dv / de, rcond=None)
        c2 = np.sum((dv / de - np.einsum('ij,j->i', W, p)) ** 2)
        cov = np.linalg.inv(np.einsum('ij,ik->jk', W, W))
        print('   %-28s chi2 %.1f with %d numbers; values %s errors %s' % (tag, c2, X.shape[1], np.round(p, 1).tolist(), np.round(np.sqrt(np.diag(cov)), 1).tolist()))
        out['keck_' + tag.replace(' ', '_')] = dict(chi2=float(c2), p=p.tolist(), e=np.sqrt(np.diag(cov)).tolist())
    # DESI RR Lyrae against DESI's BHB list
    bb = S.list_bhb()
    j, _ = S.sphere_match(bb['ra'], bb['dec'], t['ra'], t['dec'], 2.0)
    i = np.where((j >= 0) & np.isfinite(vg[np.maximum(j, 0)]) & (ev[np.maximum(j, 0)] > 0))[0]
    dv, de = vg[j[i]] - bb['vgsr'][i], np.hypot(ev[j[i]], bb['ev'][i])
    print('DESI RR Lyrae minus DESI BHB list, same stars: %d, plain mean %.1f +- %.1f, median %.1f' % (len(i), dv.mean(), dv.std(ddof=1) / np.sqrt(len(i)), np.median(dv)))
    out['rr_bhb'] = dict(n=len(i), mean=float(dv.mean()), err=float(dv.std(ddof=1) / np.sqrt(len(i))), median=float(np.median(dv)))
    save('known', out)


def system_members(name, ra, dec, rad, p):
    u = S.unit(p['ra'], p['dec'])
    c = S.unit(np.array(ra, float), np.array(dec, float))
    m = S.dot(u, c) > np.cos(np.radians(rad))
    med = np.median(p['dm'][m])
    m &= np.abs(p['dm'] - med) < 0.35
    return m


SYSTEMS = [('Draco', 260.06, 57.92, 0.75), ('Sculptor', 15.04, -33.71, 0.75), ('Ursa Minor', 227.29, 67.22, 0.75), ('Sextans', 153.26, -1.61, 0.75),
           ('NGC 2419', 114.54, 38.88, 0.10)]


def chi_fit(sets, clip=4.0, spread=10.0, one_mean=True):
    """the error scale: one chi for all, own mean motion for every system, 10 km/s of internal spread, stars beyond 4 sigma taken out until none is left"""
    from scipy.optimize import minimize_scalar
    keep = [np.ones(len(s['mu']), bool) for s in sets]

    def stats(chi):
        tot, dist = 0.0, []
        for s, k in zip(sets, keep):
            C = chi ** 2 * s['C'] + s['int'][:, None, None] ** 2 * np.eye(2)
            w, ld = E.inv_small(C)
            H = np.einsum('nij->ij', w[k])
            m = np.linalg.solve(H, np.einsum('nij,nj->i', w[k], s['mu'][k]))
            d = s['mu'] - m
            q = np.einsum('ni,nij,nj->n', d, w, d)
            tot += -0.5 * np.sum(q[k] + ld[k])
            dist.append(q)
        return tot, dist
    for _ in range(50):
        r = minimize_scalar(lambda c: -stats(c)[0], bounds=(0.5, 2.5), method='bounded', options=dict(xatol=1e-6))
        q = stats(r.x)[1]
        new = [x < clip ** 2 for x in q]
        if all((a == b).all() for a, b in zip(new, keep)):
            break
        keep = new
    c = r.x
    h = 1e-3
    curv = -(stats(c + h)[0] - 2 * stats(c)[0] + stats(c - h)[0]) / h ** 2
    # each system's mean uses up two numbers; for the unbiased scale count them
    n = sum(int(k.sum()) for k in keep)
    return c, curv ** -0.5, keep, n


def part_chi():
    p = S.list_pm()
    S.add_place(p)
    sets, info = [], []
    for nm, ra, dec, rad in SYSTEMS:
        m = system_members(nm, ra, dec, rad, p)
        q = S.cut(p, m)
        C = np.empty((m.sum(), 2, 2))
        C[:, 0, 0], C[:, 1, 1] = q['pmra_error'] ** 2, q['pmdec_error'] ** 2
        C[:, 0, 1] = C[:, 1, 0] = q['pmra_error'] * q['pmdec_error'] * q['pmra_pmdec_corr']
        sets.append(dict(name=nm, mu=np.stack([q['pmra'], q['pmdec']], 1), C=C, int=10.0 / (S.KMAS * q['dist']), g=q['g']))
    chi, e, keep, n = chi_fit(sets)
    out = dict(chi=float(chi), err=float(e), n=n, per={})
    N = sum(len(s['mu']) for s in sets)
    print('error scale from %d stars (%d left out by the 4-sigma rule) in %d systems: chi = %.3f +- %.3f; counting the fitted means: %.3f' % (n, N - n, len(sets), chi, e, chi * np.sqrt(n / (n - len(sets)))))
    out['chi_dof'] = float(chi * np.sqrt(n / (n - len(sets))))
    for s in sets:
        c, ee, k, nn = chi_fit([s])
        out['per'][s['name']] = [float(c), float(ee), nn, float(np.median(s['g']))]
        print('   %-11s chi %.3f +- %.3f, %d stars, median G %.2f' % (s['name'], c, ee, nn, np.median(s['g'])))
    # does it depend on brightness? (for later)
    g = np.concatenate([s['g'][k] for s, k in zip(sets, keep)])
    for lo, hi in ((0, 20.0), (20.0, 20.3), (20.3, 21.5)):
        sub = []
        for s, k in zip(sets, keep):
            w = k & (s['g'] >= lo) & (s['g'] < hi)
            if w.sum() >= 4:
                sub.append({q: (x[w] if q != 'name' else x) for q, x in s.items()})
        c, ee, k2, nn = chi_fit(sub)
        c2 = c * np.sqrt(nn / max(nn - len(sub), 1))
        out['per']['G %.1f-%.1f' % (lo, hi)] = [float(c), float(ee), nn, float(c2)]
        print('   G %.1f to %.1f: chi %.3f +- %.3f (%d stars); counting the means %.3f' % (lo, hi, c, ee, nn, c2))
    save('chi', out)


def prior():
    c = read('chi')
    return c['chi'], float(np.hypot(c['err'], 0.03))


# ---------------------------------------------------------------- made-up catalogues
def fake(rv, pm, field, th, rng, disterr=DISTERR):
    """the same stars, places, errors; speeds drawn from the model; the true distance differs from the listed one by 5 per cent"""
    f, beta, chi, eq, eb = th[0], th[1], th[7], th[8], th[9]

    def draw(o, has_pm):
        n = len(o['ra'])
        dt = o['dist'] * np.where(has_pm, 1 + disterr * rng.standard_normal(n), 1.0)
        r, q, A, ax = geometry(o, dt)
        s2 = E.spread2(field, r, beta, ALPHA)
        iso = rng.standard_normal((n, 3)) * np.sqrt(np.maximum(1 - beta, 0))[..., None] if beta <= 1 else None
        # spread (1-beta) across, 1 along the outward direction: start from sideways noise, replace the outward part
        g = iso - np.einsum('ni,ni->n', iso, q)[:, None] * q + rng.standard_normal(n)[:, None] * q
        v = np.einsum('nij,j->ni', A, th[2:7]) + f * np.sqrt(s2)[:, None] * g
        sun = np.einsum('nij,j->ni', ax, S.VSUN)
        a = rng.standard_normal((n, 2))
        rho = np.where(np.isfinite(o['pmra_pmdec_corr']), o['pmra_pmdec_corr'], 0.0)
        n1 = a[:, 0]
        n2 = rho * a[:, 0] + np.sqrt(1 - rho ** 2) * a[:, 1]
        return v, sun, dt, chi * n1 * o['pmra_error'], chi * n2 * o['pmdec_error']
    a = dict(rv)
    v, sun, dt, e1, e2 = draw(rv, np.asarray(rv['haspm'], bool))
    a['vgsr'] = v[:, 0] + rv['ev'] * rng.standard_normal(len(dt))
    a['pmra'] = (v[:, 1] - sun[:, 1]) / (S.KMAS * dt) + e1
    a['pmdec'] = (v[:, 2] - sun[:, 2]) / (S.KMAS * dt) + e2
    b = dict(pm)
    v, sun, dt, e1, e2 = draw(pm, np.ones(len(pm['ra']), bool))
    u = rng.random(len(dt))
    quasar, fast = u < eq, (u >= eq) & (u < eq + eb)
    v[fast] = E.FAST * rng.standard_normal((int(fast.sum()), 3))
    b['pmra'] = np.where(quasar, 0.0, (v[:, 1] - sun[:, 1]) / (S.KMAS * dt)) + e1
    b['pmdec'] = np.where(quasar, 0.0, (v[:, 2] - sun[:, 2]) / (S.KMAS * dt)) + e2
    return a, b


def part_mocks(a, b, ftrue, half=None):
    rv, seen = rv_stars()
    pm = pm_stars(seen)
    if half:
        m = (lambda o: o['b'] > 0) if half == 'north' else (lambda o: o['b'] < 0)
        rv, pm = pick(rv, m(rv)), pick(pm, m(pm))
    field = E.load_field(FIELD, 'B_canonical')
    th = TRUTH.copy()
    th[0] = ftrue
    _, cs = prior()
    rows = []
    for i in range(a, b):
        rng = np.random.default_rng([20261222, int(round(ftrue * 1000)), i])
        x, y = fake(rv, pm, field, th, rng)
        c0 = MOCK_CHI + cs * rng.standard_normal()                     # the measured scale has its own error
        r = solve(x, y, field, (c0, cs), slopes=False)
        rows.append(dict(i=i, f=r['f'], stat=r['stat'], lo=r['lo'], hi=r['hi'], beta=r['th'][1], th=r['th']))
        if i % 10 == 9:
            print(i + 1, 'done', flush=True)
    save('mocks_%s%.2f_%03d' % (half + '_' if half else '', ftrue, a), rows)


def part_gather():
    names = sorted(n for n in os.listdir(PARTS) if n.startswith('mocks_'))
    groups = {}
    for n in names:
        groups.setdefault(n.rsplit('_', 1)[0], []).extend(read(n[:-5]))
    out = {}
    for k, rows in groups.items():
        f = np.array([r['f'] for r in rows])
        ft = float(k.rsplit('_', 1)[1])
        s = np.array([r['stat'] for r in rows])
        cov = np.mean([(r['lo'] <= ft <= r['hi']) for r in rows])
        be = np.array([r['beta'] for r in rows])
        out[k] = dict(n=len(f), true=ft, mean=float(f.mean()), sem=float(f.std(ddof=1) / np.sqrt(len(f))), median=float(np.median(f)), scatter=float(f.std(ddof=1)),
                      stat_mean=float(s.mean()), cover=float(cov), beta_mean=float(be.mean()), beta_median=float(np.median(be)), beta_scatter=float(be.std(ddof=1)),
                      edge=int((np.abs(be - 0.95) < 1e-6).sum()))
        print('%-24s %3d catalogues: mean f %.4f +- %.4f, median %.4f, scatter %.4f, mean of the quoted errors %.4f, interval holds the truth in %.0f per cent; beta mean %.2f median %.2f' % (
            k, len(f), f.mean(), out[k]['sem'], np.median(f), out[k]['scatter'], s.mean(), 100 * cov, be.mean(), np.median(be)))
    save('mocksum', out)


# ---------------------------------------------------------------- the stars
def grade(r, bias, scat):
    """raw fit to the graded numbers: bias factor, larger of the fit's error and the scatter of the made-up catalogues, slope part, word"""
    f = r['f'] / bias
    st = max(r['stat'], scat)
    sg = float(np.hypot(st, r['slope']))
    z = (f - 1) / sg
    w = word(z) if sg <= 0.15 else 'NO VERDICT (error above 0.15); by z alone ' + word(z)
    return dict(raw=r['f'], f=f, stat_fit=r['stat'], stat=st, slope=r['slope'], sigma=sg, z=z, word=w, beta=r['th'][1], drift=r['th'][2:5], v_r0=r['th'][5],
                v_phi=r['th'][6], chi=r['th'][7], eps_q=r['th'][8], eps_b=r['th'][9], lnL=r['lnL'], lo=r['lo'], hi=r['hi'], f_alpha=[r['f_lo'], r['f_hi']], tries=r['tries'])


def part_real():
    bias, scat = read('mocksum')['mocks_1.00']['mean'], read('mocksum')['mocks_1.00']['scatter']
    assert abs(bias - 1) < 0.05
    ms = read('mocksum')
    pr = prior()
    note = {}
    rv, seen = rv_stars(notes=note)
    pm = pm_stars(seen)
    out = dict(bias=bias, mock_scatter=scat, prior=pr, counts=note, pm=dict(n=len(pm['ra']), north=int((pm['b'] > 0).sum()), south=int((pm['b'] < 0).sum()),
                                                                         ps1=int((pm['src'] == 1).sum()), des=int((pm['src'] == 2).sum())), fits={})
    print('bias factor %.4f, scatter %.4f, error scale %.3f +- %.3f' % (bias, scat, *pr))
    for k, v in note.items():
        print('  %-4s %s' % (k, v))
    print('  motion only: %s' % out['pm'])
    for name in ('B_canonical', 'B_alt', 'H', 'N'):
        fld = E.load_field(FIELD, name)
        res = {}
        for part, sel in (('all', None), ('north', 1), ('south', -1)):
            a, b = (rv, pm) if sel is None else (pick(rv, rv['b'] * sel > 0), pick(pm, pm['b'] * sel > 0))
            r = solve(a, b, fld, pr)
            g = grade(r, bias, scat if sel is None else 0.0)
            if sel is not None:                                  # second reading: the half's own made-up catalogues
                m = ms.get('mocks_%s_1.00' % part)
                if m:
                    g['f_own_bias'] = r['f'] / m['mean']
                    g['own_scatter'] = m['scatter']
            res[part] = g
            print('%-11s %-5s f %.3f (raw %.3f) stat %.3f slope %.3f (%.3f / %.3f) total %.3f z %+.2f %s | beta %.2f drift %s v_r0 %.0f v_phi %.0f chi %.3f eps %.3f %.3f lnL %.2f' % (
                name, part, g['f'], g['raw'], g['stat'], g['slope'], g['f_alpha'][0], g['f_alpha'][1], g['sigma'], g['z'], g['word'], g['beta'], np.round(g['drift'], 0).tolist(),
                g['v_r0'], g['v_phi'], g['chi'], g['eps_q'], g['eps_b'], g['lnL']), flush=True)
        d = res['north']['f'] - res['south']['f']
        j = np.hypot(res['north']['stat'], res['south']['stat'])
        res['split'] = dict(diff=d, joint=float(j), nsig=float(d / j), SPLIT=bool(abs(d / j) > 2))
        print('            north minus south %+.3f, joint statistical error %.3f: %.2f sigma, SPLIT %s' % (d, j, d / j, res['split']['SPLIT']))
        out['fits'][name] = res
    save('real', out)


def variants():
    """name: (options of the radial-velocity lists, options of the motion list, options of the fit)"""
    v = {}
    v['v1 chi = 1'] = ({}, {}, dict(hold={7: 1.0}))
    v['v2 no contaminants'] = ({}, {}, dict(mix=False))
    v['v3 radial speeds clipped at 3 sigma'] = ({}, {}, dict(clip=3.0))
    v['v4 Sagittarius band 20 deg'] = (dict(band=20.0), dict(band=20.0), {})
    v['v5 the law at every radius'] = ({}, {}, dict(law=True))
    v['v6 counts steepen to 7.5 beyond 103 kpc'] = ({}, {}, dict(steep=(103.0, 7.5)))
    v['v7 without the BHB'] = (dict(without=('BHB',)), {}, {})
    v['v8 without the K giants'] = (dict(without=('KG',)), {}, {})
    v['v9 without RR Lyrae radial speeds'] = (dict(without=('DR', 'RL')), {}, {})
    v['v10 window 80 to 100 kpc'] = (dict(window=(80.0, 100.0)), dict(window=(80.0, 100.0)), {})
    v['v11 PS1 stars only in PM'] = ({}, dict(source=1), {})
    v['v12a distances of PM x 1.05'] = ({}, dict(scale=1.05), {})
    v['v12b distances of PM x 0.95'] = ({}, dict(scale=0.95), {})
    v['v13a Keck speeds, solar rotation +20'] = (dict(rl_rot=20.0), {}, {})
    v['v13b Keck speeds, solar rotation -20'] = (dict(rl_rot=-20.0), {}, {})
    v['v14 without DR'] = (dict(without=('DR',)), {}, {})
    v['v15 DR with a PS1 score above 0.9'] = (dict(dr_score=0.9), {}, {})
    v['v16 DR without v0_std > 25'] = (dict(dr_std=25.0), {}, {})
    v['v17 RL before DR'] = (dict(rl_first=True), {}, {})
    v['v18 the paper\'s own DR distances'] = (dict(paper_dist=True), {}, {})
    v['v19 no motion for radial-speed stars'] = (dict(motions='none'), dict(back=True), {})
    v['v20a Keck shift +24'] = (dict(rl_shift=24.0), {}, {})
    v['v20b Keck shift +64'] = (dict(rl_shift=64.0), {}, {})
    v['v21 without the Keck list'] = (dict(without=('RL',)), {}, {})
    v['v22 no Keck shift'] = (dict(rl_shift=0.0), {}, {})
    return v


def clip_rv(rv, n):
    keep = np.ones(len(rv['ra']), bool)
    while True:
        m, s = rv['vgsr'][keep].mean(), rv['vgsr'][keep].std(ddof=1)
        new = np.abs(rv['vgsr'] - m) <= n * s
        if (new == keep).all():
            return pick(rv, keep)
        keep = new


def run_variant(spec, name, pr, slopes=False, error=False, half=None):
    a, b, c = spec
    b, c = dict(b), dict(c)
    rv, seen = rv_stars(**a)
    if b.pop('back', False):
        i = rv['list'] == 'BHB'
        seen = dict(ra=rv['ra'][i], dec=rv['dec'][i])
    pm = pm_stars(seen, **b)
    if half:
        rv, pm = pick(rv, rv['b'] * half > 0), pick(pm, pm['b'] * half > 0)
    if c.pop('clip', None):
        rv = clip_rv(rv, 3.0)
    fld = E.load_field(FIELD, name.replace('B_', 'law_') if c.pop('law', False) else name)
    r = solve(rv, pm, fld, pr, slopes=slopes, error=error, **c)
    r['n'] = [len(rv['ra']), len(pm['ra'])]
    return r


def part_variants():
    ms = read('mocksum')['mocks_1.00']
    pr = prior()
    real = read('real')
    out = {}
    for name in ('B_canonical', 'B_alt', 'H'):
        g = real['fits'][name]['all']
        out[name] = {}
        for k, spec in variants().items():
            r = run_variant(spec, name, pr)
            f = r['f'] / ms['mean']
            z = (f - 1) / g['sigma']
            ch = word(z) != g['word']
            out[name][k] = dict(f=f, z=z, word=word(z), changes=bool(ch), beta=r['th'][1], n=r['n'])
            print('%-11s %-42s f %.3f z %+.2f %-11s %s beta %.2f stars %d + %d' % (name, k, f, z, word(z), 'CHANGES THE WORD' if ch else '', r['th'][1], *r['n']), flush=True)
    save('variants', out)


def part_contested():
    """the radial speeds of this lane replaced by one published sigma_r; the sideways motions stay"""
    ms = read('mocksum')['mocks_1.00']
    pr = prior()
    real = read('real')
    rv, seen = rv_stars()
    pm = pm_stars(seen)
    out = {}
    pubs = [('K giants', 101.4, 6.1, 92.0), ('H3+ giants', 77.0, 4.5, 100.0), ('Keck RR Lyrae', 70.0, 7.0, 100.0)]
    for name in ('B_canonical', 'B_alt', 'H'):
        fld = E.load_field(FIELD, name)
        g = real['fits'][name]['all']
        groups = make_groups(rv, pm, fld)
        new = []
        for q in groups:
            if q.k == 3:
                new.append(E.Group(q.y[:, 1:], q.A[:, 1:], q.q[:, 1:], q.M[:, 1:, 1:], q.K[:, 1:, 1:], q.spread))
            elif q.k == 2:
                new.append(q)
        out[name] = {}
        for nm, s, e, rad in pubs:
            f = E.Fit(new, pr)
            f.extra = (E.SpreadTable(fld, np.array([rad]), ALPHA), s, e)
            f.best()
            v = f.th[0] / ms['mean']
            z = (v - 1) / g['sigma']
            out[name][nm] = dict(f=float(v), z=float(z), word=word(z), changes=bool(word(z) != g['word']), beta=float(f.th[1]))
            print('%-11s radial speeds replaced by %-14s %.1f +- %.1f at %.0f kpc: f %.3f z %+.2f %-11s %s beta %.2f' % (name, nm, s, e, rad, v, z, word(z), 'CHANGES THE WORD' if word(z) != g['word'] else '', f.th[1]))
    save('contested', out)


# ================================================================ the second method: plain variances, the balance equation by hand
S0R, S0T = 85.0, 80.0                                              # rough spreads, used only to weigh the stars


def _wls(X, y, W):
    """weighted least squares with a full weight matrix per star; X (n, k, p), y (n, k), W (n, k, k)"""
    H = np.einsum('nki,nkl,nlj->ij', X, W, X)
    return np.linalg.solve(H, np.einsum('nki,nkl,nl->i', X, W, y))


def moments(rv, pm, chi, mode='variance', idx=None, clip=4.0, rng=None):
    """spread toward/away and spread sideways (per component) after taking out a common drift; measurement errors subtracted.
    variance: weighted mean of (residual^2 - error^2). percentile: the spread for which 68.27 per cent of the residuals lie within one total sigma.
    Returns sigma_r^2, sigma_t^2, mean radius of each"""
    r, q, A, ax = geometry(rv)
    n = len(r)
    i = np.arange(n) if idx is None else idx[0]
    y, e = rv['vgsr'][i], rv['ev'][i]
    X = A[i][:, 0, :4]
    w = 1.0 / (S0R ** 2 + e ** 2)
    p = _wls(X[:, None, :], y[:, None], w[:, None, None])
    d = y - np.einsum('ij,j->i', X, p)
    nd = len(y)
    if mode == 'variance':
        w2 = w ** 2
        sr2 = np.sum(w2 * (d ** 2 * nd / (nd - 4.0) - e ** 2)) / w2.sum()
        rr = np.sum(w2 * r[i]) / w2.sum()
    else:
        sr2 = _by_percentile(d * np.sqrt(nd / (nd - 4.0)), e ** 2)
        rr = r[i].mean()
    # sideways: all stars with a motion, radial-speed stars included
    ys, Cs, Xs, rs = [], [], [], []
    for o, m in ((rv, np.asarray(rv['haspm'], bool)), (pm, None)):
        rr0, q0, A0, ax0 = geometry(o)
        k = S.KMAS * o['dist']
        hel = np.stack([k * o['pmra'], k * o['pmdec']], axis=1)
        v = hel + np.einsum('nij,j->ni', ax0, S.VSUN)[:, 1:]
        C = chi ** 2 * pm_cov(o) + DISTERR ** 2 * hel[:, :, None] * hel[:, None, :]
        m = np.ones(len(rr0), bool) if m is None else m
        ys.append(v[m]); Cs.append(C[m]); Xs.append(A0[m][:, 1:, :]); rs.append(rr0[m])
    y, C, X, rt = np.concatenate(ys), np.concatenate(Cs), np.concatenate(Xs), np.concatenate(rs)
    if idx is not None:
        j = idx[1]
        y, C, X, rt = y[j], C[j], X[j], rt[j]
    keep = np.ones(len(y), bool)
    for _ in range(30):
        W = E.inv_small(C + S0T ** 2 * np.eye(2))[0]
        p = _wls(X[keep], y[keep], W[keep])
        d = y - np.einsum('nij,j->ni', X, p)
        new = np.einsum('ni,nij,nj->n', d, W, d) < clip ** 2
        if (new == keep).all():
            break
        keep = new
    d, Ck, rk = d[keep], C[keep], rt[keep]
    tr = Ck[:, 0, 0] + Ck[:, 1, 1]
    dof = 2.0 * len(d) / (2.0 * len(d) - 5.0)
    if mode == 'variance':
        w2 = 1.0 / (2 * S0T ** 2 + tr) ** 2
        st2 = 0.5 * np.sum(w2 * ((d ** 2).sum(1) * dof - tr)) / w2.sum()
        rtm = np.sum(w2 * rk) / w2.sum()
    else:
        st2 = _by_percentile((d * np.sqrt(dof)).ravel(), np.stack([Ck[:, 0, 0], Ck[:, 1, 1]], 1).ravel())
        rtm = rk.mean()
    return sr2, st2, rr, rtm, int((~keep).sum())


def _by_percentile(d, var, level=0.6826894921):
    f = lambda s2: np.mean(d ** 2 < s2 + var) - level
    lo, hi = -var.min() * 0.999, 500.0 ** 2
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def by_hand(rv, pm, field, chi, alpha=ALPHA, mode='variance', idx=None):
    """V^2 = (alpha - 2) sigma_r^2 + 2 sigma_t^2 (flat curve, steady spreads); f = V / circular speed of the model at the stars"""
    sr2, st2, rr, rt, nout = moments(rv, pm, chi, mode, idx)
    a, b = (alpha - 2) * sr2, 2 * st2
    vm2 = (a * field.vc(rr) ** 2 + b * field.vc(rt) ** 2) / (a + b)
    return np.sqrt(max(a + b, 0.0) / vm2), sr2, st2, nout


def part_second_mocks(a, b, ftrue):
    rv, seen = rv_stars()
    pm = pm_stars(seen)
    field = E.load_field(FIELD, 'B_canonical')
    th = TRUTH.copy()
    th[0] = ftrue
    _, cs = prior()
    out = {'variance': [], 'percentile': []}
    for i in range(a, b):
        rng = np.random.default_rng([20261222, int(round(ftrue * 1000)), i])
        x, y = fake(rv, pm, field, th, rng)
        c0 = MOCK_CHI + cs * rng.standard_normal()
        for m in out:
            f, sr2, st2, nout = by_hand(x, y, field, c0, mode=m)
            out[m].append([float(f), float(sr2), float(st2), nout])
    res = {}
    for m, v in out.items():
        v = np.array(v)
        res[m] = dict(n=len(v), true=ftrue, mean=float(v[:, 0].mean()), scatter=float(v[:, 0].std(ddof=1)), sr=float(np.sqrt(v[:, 1].mean())), st=float(np.sqrt(v[:, 2].mean())),
                      out=float(v[:, 3].mean()))
        print('second method, %-10s true f %.2f: mean %.4f +- %.4f, scatter %.4f; sigma_r %.1f sigma_t %.1f; stars clipped %.1f' % (
            m, ftrue, res[m]['mean'], res[m]['scatter'] / np.sqrt(len(v)), res[m]['scatter'], res[m]['sr'], res[m]['st'], res[m]['out']))
    save('second_mocks_%.2f' % ftrue, res)


def second_error(rv, pm, field, chi, mode, nboot=600, seed=7):
    """resampling the stars with replacement"""
    n1, n2 = len(rv['ra']), int(np.sum(rv['haspm'])) + len(pm['ra'])
    rng = np.random.default_rng(seed)
    v = []
    for _ in range(nboot):
        idx = (rng.integers(0, n1, n1), rng.integers(0, n2, n2))
        try:
            v.append(by_hand(rv, pm, field, chi, mode=mode, idx=idx)[0])
        except (np.linalg.LinAlgError, ZeroDivisionError):
            pass
    return float(np.std(v, ddof=1))


def part_second():
    rv, seen = rv_stars()
    pm = pm_stars(seen)
    chi, _ = prior()
    out = {}
    cal = read('second_mocks_1.00')
    for name in ('B_canonical', 'B_alt', 'H'):
        fld = E.load_field(FIELD, name)
        out[name] = {}
        for part, sel in (('all', 0), ('north', 1), ('south', -1)):
            a, b = (rv, pm) if sel == 0 else (pick(rv, rv['b'] * sel > 0), pick(pm, pm['b'] * sel > 0))
            for mode in ('variance', 'percentile'):
                f, sr2, st2, nout = by_hand(a, b, fld, chi, mode=mode)
                bs = cal[mode]['mean']
                er = second_error(a, b, fld, chi, mode)
                sl = abs(by_hand(a, b, fld, chi, AHI, mode)[0] - by_hand(a, b, fld, chi, ALO, mode)[0]) / 2
                sg = np.hypot(er, sl)
                sr, st = np.sign(sr2) * abs(sr2) ** 0.5, np.sign(st2) * abs(st2) ** 0.5
                out[name][part + ' ' + mode] = dict(f=f / bs, err=er, slope=sl, sigma=float(sg), z=float((f / bs - 1) / sg), sigma_r=float(sr), sigma_t=float(st), clipped=nout)
                print('%-11s %-5s %-10s f %.3f +- %.3f (resampling) +- %.3f (slope), z %+.2f; sigma_r %.1f sigma_t %.1f km/s, stars clipped %d' % (
                    name, part, mode, f / bs, er, sl, (f / bs - 1) / sg, sr, st, nout), flush=True)
    # three bins in radius, canonical
    fld = E.load_field(FIELD, 'B_canonical')
    print('bins, one drift per bin, canonical')
    out['bins'] = {}
    for lo, hi in ((80, 90), (90, 100), (100, 120)):
        a, b = pick(rv, (rv['r'] >= lo) & (rv['r'] < hi)), pick(pm, (pm['r'] >= lo) & (pm['r'] < hi))
        f, sr2, st2, nout = by_hand(a, b, fld, chi)
        er = second_error(a, b, fld, chi, 'variance')
        sr, st = np.sign(sr2) * abs(sr2) ** 0.5, np.sign(st2) * abs(st2) ** 0.5
        out['bins']['%d-%d' % (lo, hi)] = dict(f=float(f), err=er, sigma_r=float(sr), sigma_t=float(st), n=[len(a['ra']), len(b['ra'])])
        print('   %d to %d kpc: %d radial speeds, %d motions only: sigma_r %.1f sigma_t %.1f, f %.3f +- %.3f' % (lo, hi, len(a['ra']), len(b['ra']), sr, st, f, er), flush=True)
    save('second', out)


def part_collect():
    out = {k: read(k) for k in ('known', 'chi', 'mocksum', 'real', 'variants', 'contested', 'second')}
    out['second_mocks'] = {k: read('second_mocks_' + k) for k in ('1.00', '0.80')}
    lines = ['FHS2 blind repeat: numbers written before any forbidden file was opened. Information only.', '']
    r = out['real']
    lines.append('Bias factor from %d made-up catalogues: %.4f (scatter %.4f, interval holds the truth in %.0f per cent)' % (
        out['mocksum']['mocks_1.00']['n'], r['bias'], r['mock_scatter'], 100 * out['mocksum']['mocks_1.00']['cover']))
    lines.append('Stars: ' + '; '.join('%s %d (north %d)' % (k, v['kept'], v['north']) for k, v in r['counts'].items()) + '; motion only %d (north %d)' % (r['pm']['n'], r['pm']['north']))
    lines.append('')
    lines.append('%-12s %-6s %7s %7s %7s %7s %7s  %-12s %6s  %s' % ('pull', 'part', 'f', 'stat', 'slope', 'total', 'z', 'word', 'beta', 'drift U, v_r0, v_phi'))
    for n in ('B_canonical', 'B_alt', 'H'):
        chg = [k for k, v in out['variants'][n].items() if v['changes']]
        con = [k for k, v in out['contested'][n].items() if v['changes']]
        for part in ('all', 'north', 'south'):
            g = r['fits'][n][part]
            lines.append('%-12s %-6s %7.3f %7.3f %7.3f %7.3f %+7.2f  %-12s %6.2f  %s %.0f %.0f' % (
                n, part, g['f'], g['stat'], g['slope'], g['sigma'], g['z'], g['word'], g['beta'], [round(x) for x in g['drift']], g['v_r0'], g['v_phi']))
        sp = r['fits'][n]['split']
        lines.append('             north minus south %+.3f = %.1f joint statistical errors; SPLIT %s' % (sp['diff'], sp['nsig'], sp['SPLIT']))
        lines.append('             FRAGILE: %s (%s)' % (bool(chg), '; '.join(chg)))
        lines.append('             CONTESTED: %s (%s)' % (bool(con), '; '.join(con)))
    lines.append('')
    lines.append('Second method (variances, balance equation by hand):')
    for n in ('B_canonical', 'B_alt', 'H'):
        for k, g in out['second'][n].items():
            lines.append('%-12s %-17s f %.3f +- %.3f (total %.3f) z %+.2f  sigma_r %.1f sigma_t %.1f' % (n, k, g['f'], g['err'], g['sigma'], g['z'], g['sigma_r'], g['sigma_t']))
    lines.append('')
    lines.append('What the attacks found (one text file per attack; f canonical unless said):')
    for n in ('known', 'chi', 'onestar', 'wrongstars', 'influence', 'split', 'lists', 'leftout', 'clumps', 'patches', 'motions', 'errors', 'shape', 'pieces', 'mass', 'shift', 'moduli', 'wrongway'):
        q = os.path.join(PARTS, n + '.log')
        if os.path.exists(q):
            lines.append('')
            lines.append('--- ' + n)
            lines += open(q).read().rstrip('\n').split('\n')
            j = os.path.join(PARTS, n + '.json')
            if os.path.exists(j) and n not in out:
                out[n] = read(n)
    with open(os.path.join(HERE, 'fhs2_blind.out'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    with open(os.path.join(HERE, 'fhs2_blind.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    print('\n'.join(lines))


if __name__ == '__main__':
    a = sys.argv[1:]
    np.set_printoptions(linewidth=170)
    if a[0] == 'known':
        part_known()
    elif a[0] == 'chi':
        part_chi()
    elif a[0] == 'mocks':
        part_mocks(int(a[1]), int(a[2]), float(a[3]), a[4] if len(a) > 4 else None)
    elif a[0] == 'gather':
        part_gather()
    elif a[0] == 'real':
        part_real()
    elif a[0] == 'variants':
        part_variants()
    elif a[0] == 'contested':
        part_contested()
    elif a[0] == 'second':
        part_second()
    elif a[0] == 'collect':
        part_collect()
    elif a[0] == 'second_mocks':
        part_second_mocks(int(a[1]), int(a[2]), float(a[3]))
    else:
        sys.exit(__doc__)
