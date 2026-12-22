"""FHS2 blind repeat, part 3: what single thing moves f by more than one error? Whole sky unless said; canonical pull unless said.
Run: python3 -I attack_blind.py PART"""
import importlib.util
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sp = importlib.util.spec_from_file_location('fhs2_blind', os.path.join(HERE, 'fhs2_blind.py'))
P = importlib.util.module_from_spec(sp)
sp.loader.exec_module(P)
S, E = P.S, P.E
BIAS = P.read('mocksum')['mocks_1.00']['mean']
PR = P.prior()
CAN = E.load_field(P.FIELD, 'B_canonical')
ALT = E.load_field(P.FIELD, 'B_alt')


def quick(rv, pm, fld=CAN, pr=PR, error=False, **kw):
    f = E.Fit(P.make_groups(rv, pm, fld, **{k: v for k, v in kw.items() if k in ('alpha', 'steep', 'mix', 'disterr', 'extra_pm')}), pr, kw.get('hold'))
    f.best([E.START, np.where(np.arange(10) == 1, -1.0, E.START)])
    if error:
        s = f.error()[0]
        return f.th[0] / BIAS, f.th, f.top, s
    return f.th[0] / BIAS, f.th, f.top


def influence():
    """every star left out in turn"""
    rv, seen = P.rv_stars()
    pm = P.pm_stars(seen)
    f0, th0, l0, s0 = quick(rv, pm, error=True)
    print('all stars: f %.3f +- %.3f beta %.2f' % (f0, s0, th0[1]))
    sp, es = S.side_speed(rv)
    rows = []
    for i in range(len(rv['ra'])):
        m = np.ones(len(rv['ra']), bool)
        m[i] = False
        f, th, l = quick(P.pick(rv, m), pm)
        rows.append((f - f0, 'RV ' + rv['list'][i], i, rv['l'][i], rv['b'][i], rv['dist'][i], rv['r'][i], rv['g'][i], rv['vgsr'][i], sp[i], es[i], th[1]))
    ax = S.local_axes(pm['ra'], pm['dec'])
    k = S.KMAS * pm['dist']
    ve, vn = k * pm['pmra'] + S.dot(ax[:, 1], S.VSUN), k * pm['pmdec'] + S.dot(ax[:, 2], S.VSUN)
    ee = k * np.sqrt(0.5 * (pm['pmra_error'] ** 2 + pm['pmdec_error'] ** 2))
    for i in range(len(pm['ra'])):
        m = np.ones(len(pm['ra']), bool)
        m[i] = False
        f, th, l = quick(rv, P.pick(pm, m))
        rows.append((f - f0, 'PM', i, pm['l'][i], pm['b'][i], pm['dist'][i], pm['r'][i], pm['g'][i], np.nan, np.hypot(ve[i], vn[i]), ee[i], th[1]))
    rows.sort(key=lambda q: -abs(q[0]))
    print('the 16 stars that move f most when left out:')
    for q in rows[:16]:
        print('  %+.3f  %-6s #%-3d l %5.1f b %+5.1f dist %5.1f r %5.1f G %5.2f radial %6.0f sideways %5.0f +- %3.0f  beta then %.2f' % q)
    d = np.array([q[0] for q in rows])
    print('scatter of all the others (rms of single-star shifts) %.4f; jackknife error %.3f, without the first star %.3f' % (d[1:].std(), np.sqrt(np.sum((d - d.mean()) ** 2)), np.sqrt(np.sum((d[1:] - d[1:].mean()) ** 2))))
    P.save('influence', [list(map(lambda x: x if isinstance(x, str) else float(x), q)) for q in rows])


def fast_giant(rv):
    """the K giant 2.94 errors above the escape speed: position in the list"""
    return (rv['list'] == 'KG') & (np.abs(rv['ra'] - 47.5132) < 1e-3)


def onestar():
    """the K giant that sits on the edge of the 'too fast' rule: who is it, and the whole grading without it"""
    k = S.attach_gaia(S.add_place(S.list_kg()))
    i = np.where(np.abs(k['ra'] - 47.5132) < 1e-3)[0][0]
    sp, es = S.side_speed(S.cut(k, np.arange(len(k['ra'])) == i))
    kk = S.KMAS * k['dist'][i]
    hel = kk * np.hypot(k['pmra'][i], k['pmdec'][i])
    print('l %.1f b %.1f, distance %.1f kpc, modulus error %.2f mag, chance of being a clear giant %.2f, [Fe/H] %.2f, G %.2f, parallax %.3f +- %.3f mas (at that distance: %.3f)' % (
        k['l'][i], k['b'][i], k['dist'][i], k['edm'][i], k['prgb'][i], k['feh'][i], k['g'][i], k['plx'][i], k['eplx'][i], 1 / k['dist'][i]))
    print('motion %.3f, %.3f mas/yr; sideways %.0f +- %.0f km/s in the Galactic frame; 5 per cent of the distance adds %.0f' % (k['pmra'][i], k['pmdec'][i], sp[0], es[0], 0.05 * hel))
    chi = PR[0]
    for tag, e in (('errors as printed', es[0]), ('errors times chi', es[0] * chi), ('with the distance error too', np.hypot(es[0] * chi, 0.05 * hel)), ('smaller component error only', kk * min(k['pmra_error'][i], k['pmdec_error'][i])),
                   ('larger component error only', kk * max(k['pmra_error'][i], k['pmdec_error'][i])), ('root mean square of the two', kk * np.hypot(k['pmra_error'][i], k['pmdec_error'][i]) / 2 ** 0.5)):
        print('   above 533 km/s by %.2f errors (%s)' % ((sp[0] - 533) / e, tag))
    ax = S.local_axes(k['ra'][i:i + 1], k['dec'][i:i + 1])[0]
    for d in (1.0, 3.0, 10.0, 40.0, 60.0, 78.2):
        ve, vn = S.KMAS * d * k['pmra'][i], S.KMAS * d * k['pmdec'][i]
        print('   if it were at %4.0f kpc: sideways %.0f km/s as seen from the Sun, %.0f in the Galactic frame' % (d, np.hypot(ve, vn), np.hypot(ve + np.sum(ax[1] * S.VSUN), vn + np.sum(ax[2] * S.VSUN))))
    print('   chi squared of its motion against a halo with 70 km/s sideways: %.0f for 2' % ((sp[0] ** 2) / (70 ** 2 + es[0] ** 2)))
    rv, seen = P.rv_stars()
    pm = P.pm_stars(seen)
    out = {}
    cases = [('as frozen', rv), ('without the K giant', P.pick(rv, ~fast_giant(rv)))]
    r2 = dict(rv)
    r2['haspm'] = rv['haspm'] & ~fast_giant(rv)
    cases.append(('K giant with its radial speed only', r2))
    scat = P.read('mocksum')['mocks_1.00']['scatter']
    for tag, x in cases:
        for name in ('B_canonical', 'B_alt', 'H'):
            fld = E.load_field(P.FIELD, name)
            got = {}
            for part, sel in (('all', 0), ('north', 1), ('south', -1)):
                a, b = (x, pm) if sel == 0 else (P.pick(x, x['b'] * sel > 0), P.pick(pm, pm['b'] * sel > 0))
                g = P.grade(P.solve(a, b, fld, PR), BIAS, scat if sel == 0 else 0.0)
                got[part] = g
                print('%-34s %-11s %-5s f %.3f stat %.3f (fit %.3f) slope %.3f total %.3f z %+.2f %-11s beta %.2f drift %s %.0f %.0f lnL %.2f' % (
                    tag, name, part, g['f'], g['stat'], g['stat_fit'], g['slope'], g['sigma'], g['z'], g['word'], g['beta'], np.round(g['drift']).tolist(), g['v_r0'], g['v_phi'], g['lnL']), flush=True)
            d = got['north']['f'] - got['south']['f']
            j = np.hypot(got['north']['stat'], got['south']['stat'])
            print('%-34s %-11s north minus south %+.3f, %.1f joint errors' % (tag, name, d, d / j), flush=True)
            out[tag + ' | ' + name] = got
    P.save('onestar', out)


def spread_1d(v, e):
    """mean and spread of radial speeds by maximum likelihood, with the errors taken out; error of the spread by the usual formula"""
    from scipy.optimize import minimize
    f = lambda p: 0.5 * np.sum((v - p[0]) ** 2 / (p[1] ** 2 + e ** 2) + np.log(p[1] ** 2 + e ** 2))
    r = minimize(f, [np.mean(v), max(np.std(v), 20)], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6))
    m, sg = r.x[0], abs(r.x[1])
    n = len(v)
    sg *= np.sqrt(n / max(n - 1.0, 1))
    err = np.sqrt((sg ** 2 + np.mean(e ** 2)) / n)
    return m, err, sg, (sg ** 2 + np.mean(e ** 2)) / max(sg, 1.0) / np.sqrt(2 * max(n - 1, 1))


def lists():
    """radial speeds list by list and half by half; then f with one list of radial speeds at a time"""
    rv, seen = P.rv_stars()
    pm = P.pm_stars(seen)
    rv = P.pick(rv, ~fast_giant(rv))
    print('radial speeds in the Galactic frame (the fast K giant left out): mean and spread with the errors taken out')
    out = {}
    for half, w in (('all', rv['b'] != 99), ('north', rv['b'] > 0), ('south', rv['b'] < 0)):
        for k in ('BHB', 'KG', 'DR', 'RL', 'any'):
            m = w & ((rv['list'] == k) | (k == 'any'))
            if m.sum() < 3:
                print('  %-6s %-4s only %d' % (half, k, m.sum()))
                continue
            a = spread_1d(rv['vgsr'][m], rv['ev'][m])
            out[half + ' ' + k] = [int(m.sum())] + [float(x) for x in a]
            print('  %-6s %-4s %3d stars: mean %+6.1f +- %4.1f, spread %5.1f +- %4.1f, median error %4.1f, median radius %5.1f' % (half, k, m.sum(), a[0], a[1], a[2], a[3], np.median(rv['ev'][m]), np.median(rv['r'][m])))
    P.save('lists', out)
    print('f (canonical), fast K giant out:')
    for tag, x, y in [('all', rv, pm)] + [('only %s radial speeds + motions' % k, P.pick(rv, rv['list'] == k), pm) for k in ('BHB', 'KG', 'DR', 'RL')] + \
            [('radial-speed stars alone (no motion-only stars)', rv, P.pick(pm, pm['r'] < 0)), ('motion-only stars alone, beta held at 0.3', None, pm)]:
        for half, sel in (('all', 0), ('north', 1), ('south', -1)):
            a = x if (sel == 0 or x is None) else P.pick(x, x['b'] * sel > 0)
            b = y if sel == 0 else P.pick(y, y['b'] * sel > 0)
            kw = dict(hold={1: 0.3}) if 'held' in tag else {}
            if a is not None and len(a['ra']) < 4 and sel:
                continue
            f, th, l, s = quick(a, b, error=True, **kw)
            print('  %-52s %-5s %3d + %3d stars: f %.3f +- %.3f beta %+.2f' % (tag, half, 0 if a is None else len(a['ra']), len(b['ra']), f, s, th[1]), flush=True)


def apart(o, ra, dec):
    return np.degrees(np.arccos(np.clip(S.dot(S.unit(o['ra'], o['dec']), S.unit(np.array(float(ra)), np.array(float(dec)))), -1, 1)))


def fall(l, b):
    """RA, Dec of a Galactic direction"""
    lr, br = np.radians(l), np.radians(b)
    e = S.dot(np.array([[np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)]]), S.ROT)[0]
    return np.degrees(np.arctan2(e[1], e[0])) % 360, np.degrees(np.arcsin(e[2]))


def base(giant=False):
    rv, seen = P.rv_stars()
    pm = P.pm_stars(seen)
    return (rv if giant else P.pick(rv, ~fast_giant(rv))), pm


def three(rv, pm, tag, **kw):
    """whole sky, north, south"""
    row = []
    for sel in (0, 1, -1):
        a, b = (rv, pm) if sel == 0 else (P.pick(rv, rv['b'] * sel > 0), P.pick(pm, pm['b'] * sel > 0))
        f, th, l, s = quick(a, b, error=True, **kw)
        row += [f, s, th[1], len(a['ra']), len(b['ra'])]
    print('  %-58s all %.3f +- %.3f (b %+.2f, %d+%d) | north %.3f +- %.3f (b %+.2f, %d+%d) | south %.3f +- %.3f (b %+.2f, %d+%d)' % ((tag,) + tuple(row)), flush=True)
    return row


def clumps():
    """are the radial speeds clumped, and what do known or visible overdensities do to f"""
    rng = np.random.default_rng(4)
    rv, pm = base()
    print('pairs of radial-speed stars closer than 15 deg and 15 kpc with speeds within 30 km/s, against shuffled speeds')
    for half, w in (('all', rv['b'] != 99), ('north', rv['b'] > 0), ('south', rv['b'] < 0)):
        o = P.pick(rv, w)
        u = S.unit(o['ra'], o['dec'])
        near = (np.einsum('ik,jk->ij', u, u) > np.cos(np.radians(15.0))) & (np.abs(o['r'][:, None] - o['r'][None, :]) < 15)
        i, j = np.where(np.triu(near, 1))
        v = o['vgsr']
        n0 = np.sum(np.abs(v[i] - v[j]) < 30)
        sh = []
        for _ in range(4000):
            q = rng.permutation(v)
            sh.append(np.sum(np.abs(q[i] - q[j]) < 30))
        sh = np.array(sh)
        rms0 = np.sqrt(np.mean((v[i] - v[j]) ** 2) / 2)
        print('   %-6s %d near pairs, %d with close speeds; shuffled %.1f +- %.1f, chance %.4f; spread inside near pairs %.0f km/s, of all %.0f km/s' % (half, len(i), n0, sh.mean(), sh.std(), np.mean(sh >= n0), rms0, v.std(ddof=1)))
    print('f (canonical, over the bias factor), fast K giant out:')
    res = {}
    res['none'] = three(rv, pm, 'nothing more taken out')
    cuts = []
    ra, dec = fall(231.0, 33.0)
    cuts.append(('cold northern group (17 deg round l 231 b +33)', lambda o: apart(o, ra, dec) < 17))
    cuts.append(('Outer Virgo (10 deg round RA 207 Dec -7)', lambda o: apart(o, 207, -7) < 10))
    cuts.append(('Outer Virgo and round it (RA 175-215, Dec -15 to 0)', lambda o: (o['ra'] > 175) & (o['ra'] < 215) & (o['dec'] > -15) & (o['dec'] < 0)))
    cuts.append(('Pisces (15 deg round RA 355 Dec 0)', lambda o: apart(o, 355, 0) < 15))
    cuts.append(('Pisces and the cold northern group', lambda o: (apart(o, 355, 0) < 15) | (apart(o, ra, dec) < 17)))
    cuts.append(('all three', lambda o: (apart(o, 355, 0) < 15) | (apart(o, ra, dec) < 17) | ((o['ra'] > 175) & (o['ra'] < 215) & (o['dec'] > -15) & (o['dec'] < 0))))
    for tag, fn in cuts:
        res[tag] = three(P.pick(rv, ~fn(rv)), P.pick(pm, ~fn(pm)), 'without ' + tag)
    for band in (20.0, 25.0, 30.0):
        m = lambda o: np.abs(S.sgr_latitude(o['ra'], o['dec'])) >= band
        res['band %d' % band] = three(P.pick(rv, m(rv)), P.pick(pm, m(pm)), 'Sagittarius band %d deg' % band)
    P.save('clumps', res)


def patches(rad='15'):
    """a circle round every radial-speed star taken out in turn: the circles that move f most"""
    rad = float(rad)
    for giant in (False,):
        rv, pm = base(giant)
        f0, th0, l0, s0 = quick(rv, pm, error=True)
        rows = []
        for i in range(len(rv['ra'])):
            a, b = apart(rv, rv['ra'][i], rv['dec'][i]) >= rad, apart(pm, rv['ra'][i], rv['dec'][i]) >= rad
            f, th, l = quick(P.pick(rv, a), P.pick(pm, b))
            rows.append((f - f0, rv['l'][i], rv['b'][i], int((~a).sum()), int((~b).sum()), th[1]))
        rows.sort(key=lambda q: q[0])
        print('whole sky f %.3f +- %.3f; %.0f-degree circles taken out:' % (f0, s0, rad))
        for q in rows[:4] + rows[-6:]:
            print('   %+.3f  circle at l %5.1f b %+5.1f (%d radial speeds, %d motions) beta then %.2f' % q)
        P.save('patches%d' % rad, rows)


def sideways(o, chi, sel=None):
    """sideways spread per component with the errors taken out, one drift, plain variances; and the error scale that would make a 70 km/s spread vanish"""
    r, q, A, ax = P.geometry(o)
    k = S.KMAS * o['dist']
    hel = np.stack([k * o['pmra'], k * o['pmdec']], axis=1)
    v = hel + np.einsum('nij,j->ni', ax, S.VSUN)[:, 1:]
    C0, D = P.pm_cov(o), P.DISTERR ** 2 * hel[:, :, None] * hel[:, None, :]
    W = E.inv_small(chi ** 2 * C0 + D + 70.0 ** 2 * np.eye(2))[0]
    X = A[:, 1:, :3]                                    # a common drift only: three numbers
    p = P._wls(X, v, W)
    d = v - np.einsum('nij,j->ni', X, p)
    n = len(d)
    dof = 2.0 * n / (2.0 * n - 3)
    t0, tD = C0[:, 0, 0] + C0[:, 1, 1], D[:, 0, 0] + D[:, 1, 1]
    w = 1.0 / (2 * 70.0 ** 2 + chi ** 2 * t0 + tD) ** 2
    d2 = (d ** 2).sum(1) * dof
    s2 = lambda c: 0.5 * np.sum(w * (d2 - c * c * t0 - tD)) / w.sum()
    each = 0.5 * (d2 - chi ** 2 * t0 - tD)
    es2 = np.sqrt(np.sum(w ** 2 * (each - s2(chi)) ** 2)) / w.sum()
    need = np.sqrt(max((0.5 * np.sum(w * (d2 - tD)) - 70.0 ** 2 * w.sum()) / (0.5 * np.sum(w * t0)), 0))
    return s2(chi), es2, need, np.sqrt(np.sum(w * t0 / 2) / w.sum()), n


def motions():
    """the sideways motions, sample by sample"""
    rv, pm = base()
    m = np.asarray(rv['haspm'], bool)
    chi = PR[0]
    print('sideways spread per component, squared, errors taken out (error scale %.3f); root in km/s; the scale the errors would need for a true 70 km/s' % chi)
    out = {}
    for tag, o in (('motion-only', pm), ('radial-speed stars', P.pick(rv, m)), ('   of these K giants', P.pick(rv, m & (rv['list'] == 'KG'))), ('   of these BHB', P.pick(rv, m & (rv['list'] == 'BHB'))),
                   ('   of these RR Lyrae', P.pick(rv, m & ((rv['list'] == 'DR') | (rv['list'] == 'RL'))))):
        for half, sel in (('all', 0), ('north', 1), ('south', -1)):
            a = o if sel == 0 else P.pick(o, o['b'] * sel > 0)
            if len(a['ra']) < 4:
                continue
            s2, e2, need, me, n = sideways(a, chi)
            out[tag.strip() + ' ' + half] = [float(s2), float(e2), float(need), float(me), n]
            print('  %-22s %-5s %3d stars, typical error %4.0f: spread^2 %+7.0f +- %5.0f  (root %+5.0f); scale needed for 70 km/s: %.3f' % (tag, half, n, me, s2, e2, np.sign(s2) * abs(s2) ** 0.5, need))
    # by brightness, both kinds of RR Lyrae together
    P.save('motions', out)


def errors():
    """the error model of the faint proper motions"""
    print('f (canonical), fast K giant out; the error model of the proper motions')
    rv, pm = base()
    out = {}
    out['base'] = three(rv, pm, 'as frozen (chi prior %.3f +- %.3f)' % PR)
    for c in (0.95, 1.0, 1.05, 1.10, 1.15, 1.2):
        out['chi %.2f' % c] = three(rv, pm, 'chi held at %.2f' % c, hold={7: c})
    out['chi free'] = three(rv, pm, 'chi free, no prior', pr=(1.05, 5.0))
    for a in (0.02, 0.04, 0.06):
        # a floor in mas/yr added to every motion
        def floor(o):
            q = dict(o)
            for k in ('pmra_error', 'pmdec_error'):
                q[k] = np.hypot(o[k], a)
            q['pmra_pmdec_corr'] = o['pmra_pmdec_corr'] * o['pmra_error'] * o['pmdec_error'] / (q['pmra_error'] * q['pmdec_error'])
            return q
        out['floor %.2f' % a] = three(floor(rv), floor(pm), 'extra %.2f mas/yr on every motion' % a)
    for lim in (20.5, 20.3):
        f = lambda o: ~(o['g'] > lim)
        r2 = dict(rv)
        r2['haspm'] = np.asarray(rv['haspm'], bool) & f(rv)
        out['G %.1f' % lim] = three(r2, P.pick(pm, f(pm)), 'no motion of stars fainter than G = %.1f' % lim)
    P.save('errors', out)


def shape():
    """distances, slope, drift, anisotropy, error of the radial speeds"""
    print('f (canonical), fast K giant out')
    rv, pm = base()
    out = {}
    out['base'] = three(rv, pm, 'as frozen')
    for s in (0.90, 0.95, 1.05, 1.10):
        def sc(o):
            q = dict(o)
            q['dist'] = o['dist'] * s
            return q
        out['dist all %.2f' % s] = three(sc(rv), sc(pm), 'every distance x %.2f, same stars' % s)
    for k in ('BHB', 'KG'):
        for s in (0.85, 1.15):
            q = dict(rv)
            q['dist'] = np.where(rv['list'] == k, rv['dist'] * s, rv['dist'])
            out['dist %s %.2f' % (k, s)] = three(q, pm, 'distances of the %s x %.2f, same stars' % (k, s))
    for a in (3.4, 3.9, 4.9, 5.4):
        out['alpha %.1f' % a] = three(rv, pm, 'star-count slope %.1f' % a, alpha=a)
    out['steep'] = three(rv, pm, 'slope 4.4, then 7.5 beyond 103 kpc', steep=(103.0, 7.5))
    out['no drift'] = three(rv, pm, 'no drift at all', hold={2: 0.0, 3: 0.0, 4: 0.0, 5: 0.0, 6: 0.0})
    out['U only'] = three(rv, pm, 'constant drift only (no v_r0, no v_phi)', hold={5: 0.0, 6: 0.0})
    for b in (-0.5, 0.0, 0.3, 0.5, 0.8):
        out['beta %.1f' % b] = three(rv, pm, 'beta held at %.1f' % b, hold={1: b})
    for j in (15.0, 25.0):
        q = dict(rv)
        rr = (rv['list'] == 'DR') | (rv['list'] == 'RL')
        q['ev'] = np.where(rr, np.hypot(rv['ev'], j), rv['ev'])
        out['jitter %.0f' % j] = three(q, pm, 'RR Lyrae radial speeds: %.0f km/s more error' % j)
    P.save('shape', out)


class Robust(E.Group):
    """radial-speed stars with a small share of wrong ones (400 km/s of spread in every component), sharing eps_b with the motion-only stars"""

    def lnl(self, th, want_each=False):
        l1, g = E.Group.lnl(self, th, want_each=True)
        chi, eb = th[7], th[9]
        l3, w3, wd3 = self._gauss(self.y, E.FAST ** 2 * self.I + chi * chi * self.M + self.K)
        dM = 2 * chi * self.M
        g3 = 0.5 * (np.einsum('ni,nij,nj->n', wd3, dM, wd3) - np.einsum('nij,nji->n', w3, dM))
        top = np.maximum(l1, l3)
        e1, e3 = np.exp(l1 - top), np.exp(l3 - top)
        tot = (1 - eb) * e1 + eb * e3
        self.bad = eb * e3 / tot
        out = g * ((1 - eb) * e1 / tot)[:, None]
        out[:, 7] += self.bad * g3
        out[:, 9] = (e3 - e1) / tot
        l = top + np.log(tot)
        return (l, out) if want_each else (l.sum(), out.sum(0))


def robust_groups(rv, pm, fld, alpha=P.ALPHA, own_err=False):
    gs = P.make_groups(rv, pm, fld, alpha)
    out = []
    for g in gs:
        if g.mix:
            out.append(g)
            continue
        K = g.K
        if own_err and g.k == 3:
            K = own_distance_error(rv, g.tag, K)
        out.append(Robust(g.y, g.A, g.q, g.M, K, g.spread, tag=g.tag))
    return out


def own_distance_error(rv, idx, K):
    """K giants: the distance error of their own table in place of 5 per cent"""
    t = S.list_kg()
    K = K.copy()
    for a, i in enumerate(idx):
        if rv['list'][i] != 'KG':
            continue
        j = np.argmin(np.hypot(t['ra'] - rv['ra'][i], t['dec'] - rv['dec'][i]))
        fr = 0.4605 * t['edm'][j]
        K[a, 1:, 1:] *= (fr / P.DISTERR) ** 2
    return K


def wrongstars():
    """give the radial-speed stars the same kind of contaminant term the motion-only stars have; K giants with their own distance errors; other cuts of the edge star"""
    out = {}
    for giant in (True, False):
        rv, pm = base(giant)
        lab = 'giant in ' if giant else 'giant out'
        for tag, own, rob in (('contaminant term for all stars', False, True), ('K giants with their own distance errors', True, False), ('both', True, True)):
            row = []
            for name in ('B_canonical', 'B_alt', 'H'):
                fld = E.load_field(P.FIELD, name)
                for part, sel in (('all', 0), ('north', 1), ('south', -1)):
                    if name != 'B_canonical' and sel:
                        continue
                    a, b = (rv, pm) if sel == 0 else (P.pick(rv, rv['b'] * sel > 0), P.pick(pm, pm['b'] * sel > 0))

                    def go(alpha, err):
                        if rob:
                            gs = robust_groups(a, b, fld, alpha, own)
                        else:
                            gs = P.make_groups(a, b, fld, alpha)
                            for g in gs:
                                if own and g.k == 3:
                                    g.K = own_distance_error(a, g.tag, g.K)
                        f = E.Fit(gs, PR)
                        f.best([E.START, np.where(np.arange(10) == 1, -1.0, E.START)])
                        return f, (f.error()[0] if err else None), gs
                    f, s, gs = go(P.ALPHA, True)
                    sl = abs(go(P.AHI, False)[0].th[0] - go(P.ALO, False)[0].th[0]) / 2
                    s2 = max(s, P.read('mocksum')['mocks_1.00']['scatter']) if sel == 0 else s
                    v = f.th[0] / BIAS
                    z = (v - 1) / np.hypot(s2, sl)
                    bad = []
                    if rob:
                        for g in gs:
                            if isinstance(g, Robust):
                                g.lnl(f.th)
                                bad += [(a['list'][g.tag[q]], round(float(a['ra'][g.tag[q]]), 2), round(float(g.bad[q]), 2)) for q in np.where(g.bad > 0.3)[0]]
                    out['%s %s %s %s' % (lab, tag, name, part)] = [float(v), float(s2), float(sl), float(z), float(f.th[1])]
                    print('  %s %-42s %-11s %-5s f %.3f +- %.3f (slope %.3f) z %+.2f %-10s beta %+.2f eps_b %.3f; called wrong: %s' % (lab, tag, name, part, v, s2, sl, z, P.word(z), f.th[1], f.th[9], bad), flush=True)
    P.save('wrongstars', out)


def split(n='400', seed='11'):
    """how often do two halves of one and the same halo differ as much as the real ones? made-up skies with the fitted f, beta and drift"""
    rv, pm = base()
    f0, th0, l0 = quick(rv, pm)
    d0 = quick(P.pick(rv, rv['b'] > 0), P.pick(pm, pm['b'] > 0))[0] - quick(P.pick(rv, rv['b'] < 0), P.pick(pm, pm['b'] < 0))[0]
    th = th0.copy()
    th[0] = th0[0] / BIAS
    th[8], th[9] = max(th[8], 0.01), max(th[9], 0.01)
    v = []
    for i in range(int(n)):
        rng = np.random.default_rng([int(seed), i])
        a, b = P.fake(rv, pm, CAN, th, rng)
        pr = (th[7] + PR[1] * rng.standard_normal(), PR[1])
        v.append(quick(P.pick(a, a['b'] > 0), P.pick(b, b['b'] > 0), pr=pr)[0] - quick(P.pick(a, a['b'] < 0), P.pick(b, b['b'] < 0), pr=pr)[0])
    v = np.array(v)
    k = int(np.sum(np.abs(v - np.median(v)) >= abs(d0 - np.median(v))))
    print('north minus south: real %+.3f; made-up skies (one halo, f %.3f, beta %.2f): mean %+.3f scatter %.3f; as far from the middle in %d of %d; %.1f scatters' % (d0, th[0], th[1], v.mean(), v.std(ddof=1), k, len(v), (d0 - v.mean()) / v.std(ddof=1)))
    P.save('split', dict(real=float(d0), mean=float(v.mean()), scatter=float(v.std(ddof=1)), k=k, n=len(v)))


def shift():
    """the Keck speeds against the other lists with DIFFERENT stars: one drift for all, an own zero point for the Keck list"""
    out = {}
    sh0 = dict(BHB=0, KG=0, DR=0, RL=1)
    for lo, hi in ((50.0, 120.0), (50.0, 80.0), (80.0, 120.0)):
        for half, sel in (('all', 0), ('north', 1), ('south', -1)):
            rv, _ = P.rv_stars(window=(lo, hi), rl_shift=0.0, motions='none')
            rv = P.pick(rv, ~fast_giant(rv))
            # stars that DESI also has are kept under DESI's list by the order rule, so no star is used twice
            if sel:
                rv = P.pick(rv, rv['b'] * sel > 0)
            r, q, A, ax = P.geometry(rv)
            X = A[:, 0, :4]
            k = (rv['list'] == 'RL').astype(float)
            Y = np.column_stack([X, k])
            w = 1 / (85.0 ** 2 + rv['ev'] ** 2)
            H = np.einsum('ni,n,nj->ij', Y, w, Y)
            p_ = np.linalg.solve(H, np.einsum('ni,n,n->i', Y, w, rv['vgsr']))
            d = rv['vgsr'] - np.einsum('nj,j->n', Y, p_)
            sc = np.sqrt(np.sum(w * d ** 2) / (len(d) - 5))
            e = np.sqrt(np.linalg.inv(H)[4, 4]) * sc
            out['%d-%d %s' % (lo, hi, half)] = [float(p_[4]), float(e), int(k.sum()), int((1 - k).sum())]
            print('  %3.0f to %3.0f kpc %-5s: Keck zero point against the other lists %+6.1f +- %4.1f km/s (%d Keck stars, %d others)' % (lo, hi, half, p_[4], e, k.sum(), (1 - k).sum()))
    P.save('shift', out)


def moduli():
    """rule 1's distances against PS1's"""
    t = S.desi_rr_table()
    own = 5 * np.log10(100 * t['dh'])
    rule = own + 0.33 * t['FEH'] + 1.05 - 0.485
    p_ = S.ps1()
    sure = np.where(p_['s3ab'] > 0.9)[0]
    j, _ = S.sphere_match(t['ra'], t['dec'], p_['ra'][sure], p_['dec'][sure], 1.0)
    dm = p_['dm'][sure][np.maximum(j, 0)]
    for lo, hi in ((60, 80), (80, 120)):
        m = (j >= 0) & (t['name'] == '') & (10 ** (dm / 5 - 2) > lo) & (10 ** (dm / 5 - 2) < hi) & np.isfinite(rule)
        for tag, x in (('rule 1', rule), ('the paper', own)):
            d = x[m] - dm[m]
            mad = 1.4826 * np.median(np.abs(d - np.median(d)))
            print('  %d to %d kpc, %-9s minus PS1: %d stars, mean %+.3f, median %+.3f, rms %.3f, robust scatter %.3f mag' % (lo, hi, tag, m.sum(), d.mean(), np.median(d), d.std(ddof=1), mad))


def pieces():
    """other ways to cut the sample; fast K giant out"""
    out = {}
    print('f (canonical), other windows')
    for w in ((80.0, 90.0), (90.0, 120.0), (80.0, 100.0), (85.0, 125.0), (70.0, 120.0), (60.0, 80.0)):
        rv, seen = P.rv_stars(window=w)
        pm = P.pm_stars(seen, window=w)
        rv = P.pick(rv, ~fast_giant(rv))
        out['window %d-%d' % w] = three(rv, pm, 'window %d to %d kpc' % w)
    rv, pm = base()
    print('pieces of the sky')
    for tag, fn in (('north, l < 180', lambda o: (o['b'] > 0) & (o['l'] < 180)), ('north, l > 180', lambda o: (o['b'] > 0) & (o['l'] >= 180)), ('south, l < 180', lambda o: (o['b'] < 0) & (o['l'] < 180)),
                    ('south, l > 180', lambda o: (o['b'] < 0) & (o['l'] >= 180)), ('|b| > 50', lambda o: np.abs(o['b']) > 50), ('|b| < 50', lambda o: np.abs(o['b']) < 50)):
        a, b = P.pick(rv, fn(rv)), P.pick(pm, fn(pm))
        if len(a['ra']) < 6:
            print('  %-20s only %d radial speeds, %d motions' % (tag, len(a['ra']), len(b['ra'])))
            continue
        f, th, l, s = quick(a, b, error=True)
        out[tag] = [f, s, th[1], len(a['ra']), len(b['ra'])]
        print('  %-20s f %.3f +- %.3f beta %+.2f (%d + %d stars)' % (tag, f, s, th[1], len(a['ra']), len(b['ra'])), flush=True)
    print('Keck shift, fast K giant out')
    for v in (0.0, 24.0, 44.0, 64.0):
        r, seen = P.rv_stars(rl_shift=v)
        r = P.pick(r, ~fast_giant(r))
        out['shift %d' % v] = three(r, P.pm_stars(seen), 'Keck shift %+.0f km/s' % v)
    P.save('pieces', out)


def wrongway():
    """does the machinery notice deliberate mistakes? the Sun's motion flipped in the motions, the two motion components swapped, DESI's RR Lyrae speeds with the sign flipped"""
    rv, seen = P.rv_stars()
    pm = P.pm_stars(seen)
    f0, th0, l0 = quick(rv, pm)
    a, b = dict(rv), dict(pm)
    for o in (a, b):
        ax = S.local_axes(o['ra'], o['dec'])
        k = S.KMAS * o['dist']
        for c, key in ((1, 'pmra'), (2, 'pmdec')):                     # subtracting twice the Sun's part flips its sign once it is added back
            o[key] = o[key] - 2 * S.dot(ax[:, c], S.VSUN) / k
    f1, th1, l1 = quick(a, b)
    a, b = dict(rv), dict(pm)
    for o in (a, b):
        o['pmra'], o['pmdec'], o['pmra_error'], o['pmdec_error'] = o['pmdec'], o['pmra'], o['pmdec_error'], o['pmra_error']
    f2, th2, l2 = quick(a, b)
    a = dict(rv)
    sun = S.dot(S.local_axes(rv['ra'], rv['dec'])[:, 0], S.VSUN)
    a['vgsr'] = np.where(rv['list'] == 'DR', -(rv['vgsr'] - sun) + sun, rv['vgsr'])
    f3, th3, l3 = quick(a, pm)
    print('as it is f %.3f lnL %.1f | Sun flipped f %.3f lnL %.1f | components swapped f %.3f lnL %.1f | DESI RR Lyrae speeds flipped f %.3f lnL %.1f' % (f0, l0, f1, l1, f2, l2, f3, l3))
    P.save('wrongway', dict(base=[f0, l0], sun=[f1, l1], swap=[f2, l2], flip=[f3, l3]))


def leftout():
    """one list of radial speeds left out at a time, fast K giant out; the motions of the left-out RR Lyrae return to the motion list"""
    out = {}
    print('f (canonical), fast K giant out')
    for w in ((), ('BHB',), ('KG',), ('DR',), ('RL',), ('DR', 'RL'), ('BHB', 'KG')):
        rv, seen = P.rv_stars(without=w)
        rv = P.pick(rv, ~fast_giant(rv))
        pm = P.pm_stars(seen)
        out['without ' + '+'.join(w)] = three(rv, pm, 'without ' + ('nothing' if not w else ' and '.join(w)))
    P.save('leftout', out)


def mass():
    """the mass inside the stars' radius that each window asks for: it may not fall outward, whatever the pull"""
    G = 4.30091e-6                                                  # kpc (km/s)^2 / Msun
    out = {}
    for giant in (True, False):
        for w, rad in (((60.0, 80.0), 70.0), ((80.0, 120.0), 90.0)):
            rv, seen = P.rv_stars(window=w)
            pm = P.pm_stars(seen, window=w)
            if not giant:
                rv = P.pick(rv, ~fast_giant(rv))
            rm = np.median(np.concatenate([rv['r'], pm['r']]))
            row = []
            for a in (P.ALO, P.ALPHA, P.AHI):
                f, th, l, s = quick(rv, pm, error=True, alpha=a)
                v = f * CAN.vc(rm)
                row.append((f, s, v, v * v * rm / G / 1e11))
            out['%s %d-%d' % ('in' if giant else 'out', *w)] = [float(rm)] + [list(map(float, q)) for q in row]
            print('  fast giant %-3s window %d to %d kpc (median radius %.0f): f %.3f +- %.3f, circular speed %.0f km/s, mass inside %.2f e11 Msun; slope 3.9: %.2f, slope 4.9: %.2f' % (
                'in' if giant else 'out', *w, rm, row[1][0], row[1][1], row[1][2], row[1][3], row[0][3], row[2][3]), flush=True)
    a, b = out['out 60-80'], out['out 80-120']
    fmin = a[2][0] * CAN.vc(a[0]) * np.sqrt(a[0] / b[0]) / CAN.vc(b[0])
    e = np.hypot(b[2][1], a[2][1] * fmin / a[2][0])
    print('  smallest f at 80 to 120 kpc that keeps the enclosed mass from falling, if the inner window is right and the slope is the same: %.3f; found %.3f, %.1f joint errors below' % (fmin, b[2][0], (fmin - b[2][0]) / e))
    out['fmin'] = [float(fmin), float((fmin - b[2][0]) / e)]
    P.save('mass', out)


if __name__ == '__main__':
    globals()[sys.argv[1]](*sys.argv[2:])
