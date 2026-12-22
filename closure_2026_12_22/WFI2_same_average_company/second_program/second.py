"""WFI2, second program, stage 1. Written from FROZEN_CRITERIA.md and AMENDMENT_A1.md alone.
Run: nice -n 10 python3 second.py   (writes second.out and second.json beside itself)"""
from pairs import *
import json, time
from scipy.stats import chi2 as chi2d

RING = (500. ** 2 - 30. ** 2) / (1000. ** 2 - 700. ** 2)
VARS = ['IN'] + ['%s_%s' % (f, n) for f in FOOT for n in ('2.0', '1.15')]
NVAL = {'2.0': 2.0, '1.15': 1.15}
STR = np.round(np.arange(0, 1.0, .1), 1)
NDRAW = 4
NBOOT_SKY, NBOOT_SIM = 300, 40
NC = 12                                   # classes: 0-2 blue, 3-11 red
RED_IN_BLUE = [[5, 6], [7, 8], [9, 10, 11]]   # red classes that make up each blue star-mass bin


def red_bin_in_blue_ok():
    for (a, b), g in zip(BLUE_BINS, RED_IN_BLUE):
        assert abs(RED_BINS[g[0] - 3][0] - a) < 1e-9 and abs(RED_BINS[g[-1] - 3][1] - b) < 1e-9


red_bin_in_blue_ok()


def label(m, blue, red=None):
    red = ~blue if red is None else red
    lab = np.full(len(m), -1)
    for k, (a, b) in enumerate(BLUE_BINS):
        lab[blue & (m >= a) & (m < b)] = k
    for k, (a, b) in enumerate(RED_BINS):
        lab[red & (m >= a) & (m < b)] = 3 + k
    return lab


def prep(t, rmax=300.):
    """host-level counts and velocity bins"""
    n = len(t['m'])
    t = dict(t)
    t['kin'] = np.bincount(t['h'][(t['R'] < 500)], minlength=n).astype(float)
    t['kfl'] = np.bincount(t['h'][(t['R'] > 700)], minlength=n) * RING
    s = t['R'] < rmax
    t['ph'] = t['h'][s]
    b = [np.digitize(np.abs(t['dv'][s]), EDGES) - 1]
    if 'msim' in t:
        for f in FOOT:
            for nm in ('2.0', '1.15'):
                sc = np.ones(s.sum())
                i = t['inhalo'][s]
                Mb = NVAL[nm] * 10 ** t['m'][t['ph']] + t['mst'][s]
                sc[i] = np.sqrt(law_mass(Mb, t['r3'][s], f) / t['msim'][s])[i]
                b.append(np.digitize(np.abs(t['dv'][s] * sc), EDGES) - 1)
    t['bins'] = b
    return t


def stats(t, lab, w=None):
    """company, floor, hosts, histograms IN (12 classes) and blue classes for every variant"""
    w = np.ones(len(lab)) if w is None else w
    good = lab >= 0
    n = np.bincount(lab[good], w[good], NC)
    k = np.bincount(lab[good], (w * t['kin'])[good], NC)
    f = np.bincount(lab[good], (w * t['kfl'])[good], NC)
    pl = lab[t['ph']]
    pw = w[t['ph']]
    g = pl >= 0
    H = np.zeros((len(t['bins']), NC, NB))
    for v, b in enumerate(t['bins']):
        q = g & (b < NB) & ((pl < 3) if v else True)
        H[v] = np.bincount(pl[q] * NB + b[q], pw[q], NC * NB).reshape(NC, NB)
    return n, k, f, H


def company(n, k, f):
    n = np.maximum(n, 1e-9)
    return (k - f) / n


def offsets(n, k, f, H):
    """batched. n,k,f (...,12), H (...,nv,12,nb). Returns y (...,nv,3), ln ratio (...,3), ln sigma IN (...,12), K, coeffs"""
    K = company(n, k, f)
    nv = H.shape[-3]
    sb = fit_width(H[..., :, :3, :])[0]            # (...,nv,3)
    sr = fit_width(H[..., 0, 3:, :])[0]            # (...,9)
    Kr = K[..., 3:]
    wt = H[..., 0, 3:, :].sum(-1)
    use = (Kr > .02) & (wt > 0) & np.isfinite(sr)
    w = np.where(use, wt, 0.)
    lx = np.log(np.where(use, Kr, 1.))
    ly = np.where(use, np.log(np.where(use, sr, 1.)), 0.)
    X = np.stack([np.ones_like(lx), lx, lx ** 2], -1)
    A = np.einsum('...i,...ij,...ik->...jk', w, X, X)
    B = np.einsum('...i,...ij,...i->...j', w, X, ly)
    co = np.linalg.solve(A, B[..., None])[..., 0]
    lk = np.log(np.maximum(K[..., :3], .003))
    red = co[..., 0:1] + co[..., 1:2] * lk + co[..., 2:3] * lk ** 2
    y = np.log(sb) - red[..., None, :]
    rat = []
    for q, g in enumerate(RED_IN_BLUE):
        kr = (k[..., g].sum(-1) - f[..., g].sum(-1)) / n[..., g].sum(-1)
        rat.append(lk[..., q] - np.log(np.maximum(kr, .003)))
    return y, np.stack(rat, -1), np.log(sr), K, co


# ------------------------------------------------------------------ the sky
def sky_labels(t, blue_shift=0., pure=False, keep=None):
    b = ~t['q']
    r = t['q'].copy()
    if pure:
        b = b & (t['gr'] < .80)
        r = r & (t['gr'] > .85)
    m = t['m'] + np.where(b, blue_shift, 0.)
    if keep is not None:
        b, r = b & keep, r & keep
    return label(m, b, r)


def run_sky(margin=.15, rmax=300., nboot=NBOOT_SKY, seed=5, **kw):
    Y, RT, YB, RB, INFO = [], [], [], [], []
    for si in range(3):
        t = prep(sky_table(si, margin), rmax)
        lab = sky_labels(t, **kw)
        s0 = stats(t, lab)
        y, r, sr, K, co = offsets(*s0)
        rng = np.random.default_rng(seed + si)
        N = len(lab)
        S = [stats(t, lab, np.bincount(rng.integers(0, N, N), minlength=N).astype(float)) for _ in range(nboot)]
        yb, rb, srb, Kb, cb = offsets(*[np.stack([x[i] for x in S]) for i in range(4)])
        Y.append(y[0]); RT.append(r); YB.append(yb[:, 0]); RB.append(rb)
        sb = fit_width(s0[3][0])
        INFO.append(dict(n=s0[0], K=K, floor=s0[2] / s0[0], sig=sb[0], flat=sb[1], pairs=s0[3][0].sum(1), co=co,
                         err=np.nanstd(np.concatenate([np.log(fit_width(np.stack([x[3][0, :3] for x in S]))[0]), srb], 1), axis=0)))
    Y, RT = np.concatenate(Y), np.concatenate(RT)
    YB, RB = np.concatenate(YB, 1), np.concatenate(RB, 1)
    return dict(y=Y, r=RT, cov=np.cov(YB.T), yb=YB, rb=RB, info=INFO)


# ------------------------------------------------------------------ the simulation
def blue_share(si, margin=.15):
    """real share of blue among the real hosts against star mass (0.1 dex running bins every 0.05)"""
    t = sky_table(si, margin)
    c = np.arange(10.2, 11.76, .05)
    f = [(~t['q'])[np.abs(t['m'] - x) < (.05 if x < 11.4 else .1)].mean() for x in c]
    return c, np.array(f)


def load_simsample(si, margin=.15, rmax=300.):
    T = [sim_table(si, l, margin) for l in range(3)]
    off = np.cumsum([0] + [len(t['m']) for t in T])
    o = {}
    for k in T[0]:
        if k == 'cut':
            continue
        o[k] = np.concatenate([t[k] + off[i] if k == 'h' else t[k] for i, t in enumerate(T)])
    return prep(o, rmax)


def gaussrank(v, b, rng):
    """gaussianised rank of v inside groups b"""
    from scipy.special import ndtri
    o = np.lexsort((rng.random(len(v)), v, b))
    bb = b[o]
    n = np.bincount(b)
    st = np.concatenate([[0], np.cumsum(n)])[:-1]
    r = np.empty(len(v))
    r[o] = (np.arange(len(v)) - st[bb] + .5) / n[bb]
    return ndtri(r)


def colour(t, share, strength, seed, own=False):
    """blue flags for simulated hosts: the lowest scores at fixed star mass (0.05 dex), with the real share"""
    rng = np.random.default_rng(777 + seed)
    b = np.clip(((t['m'] - 10.2) / .05).astype(int), 0, 60)
    f = np.interp(t['m'], *share)
    if own:
        sc = -gaussrank(t['ssfr'], b, rng)
    else:
        noise = rng.standard_normal(900000)[t['idx']]           # one number per galaxy, the same in the three views
        sc = strength * gaussrank(t['mp'], b, rng) + np.sqrt(1 - strength ** 2) * noise
    from scipy.special import ndtr
    r = ndtr(gaussrank(sc, b, rng))
    return r < f


def simjob(a):
    """offsets of one sample for every link strength and draw; boot 0 is the full box"""
    si, margin, rmax, boots = a
    t = load_simsample(si, margin, rmax)
    share = blue_share(si, margin)
    out = {}
    specs = [(s, d) for s in STR for d in range(NDRAW)] + [('own', 0)]
    labs = [label(t['m'], colour(t, share, 0 if s == 'own' else s, 100 * d + int(10 * s) if s != 'own' else 0, own=s == 'own')) for s, d in specs]
    for bt in boots:
        if bt == 0:
            w = None
        else:
            w = np.random.default_rng(9000 + bt).poisson(1., 900000)[t['idx']].astype(float)   # the same in the three samples
        S = [stats(t, l, w) for l in labs]
        y, r, sr, K, co = offsets(*[np.stack([x[i] for x in S]) for i in range(4)])
        out[bt] = (y, r, K, np.exp(sr), np.stack([x[2] / np.maximum(x[0], 1e-9) for x in S]))
    return si, out


def sim_lines(margin=.15, rmax=300.):
    fn = os.path.join(CACHE, 'lines_%.2f_%.0f.npz' % (margin, rmax))
    if not os.path.exists(fn):
        chunks = np.array_split(np.arange(NBOOT_SIM + 1), 4)
        jobs = [(si, margin, rmax, [int(b) for b in c]) for si in range(3) for c in chunks]
        res = {0: {}, 1: {}, 2: {}}
        with get_context('spawn').Pool(4) as p:
            for si, o in p.imap_unordered(simjob, jobs):
                res[si].update(o)
        y = np.stack([np.concatenate([res[s][b][0] for s in range(3)], -1) for b in range(NBOOT_SIM + 1)])   # boot, spec, var, 9
        r = np.stack([np.concatenate([res[s][b][1] for s in range(3)], -1) for b in range(NBOOT_SIM + 1)])   # boot, spec, 9
        K = np.stack([res[s][0][2] for s in range(3)])
        sr = np.stack([res[s][0][3] for s in range(3)])
        fl = np.stack([res[s][0][4] for s in range(3)])
        np.savez(fn, y=y, r=r, K=K, sr=sr, fl=fl)
    f = np.load(fn)
    return {k: f[k] for k in f.files}


def curve_coeffs(L):
    """quadratic of offset against ln ratio, per boot, variant and class: (boot, var, 9, 3)"""
    y, r = L['y'][:, :-1], L['r'][:, :-1]
    out = np.empty((y.shape[0], y.shape[2], 9, 3))
    for b in range(y.shape[0]):
        for c in range(9):
            out[b, :, c] = np.polyfit(r[b, :, c], y[b, :, :, c], 2).T
    return out


def at(co, r):
    return co[..., 0] * r ** 2 + co[..., 1] * r + co[..., 2]


def solve(y, cov, lines, foot, n, null_sky=None, null_sim=None):
    """lines: (boot, var, 9) evaluated at the right ratio. Returns x, err, chi2, chance"""
    a = lines[:, VARS.index('%s_%s' % (foot, n))].copy()
    b = lines[:, 0].copy()
    d = y.copy()
    if null_sky is not None:
        d = d - null_sky
        a = a - null_sim
        b = b - null_sim
    x = .5
    for _ in range(6):
        u = np.clip(x, 0, 1)
        Cm = cov + np.cov(((1 - u) * a + u * b)[1:].T)
        Ci = np.linalg.inv(Cm)
        D = b[0] - a[0]
        q = D @ Ci @ D
        x = D @ Ci @ (d - a[0]) / q
    res = d - a[0] - x * D
    c2 = res @ Ci @ res
    return x, 1 / np.sqrt(q), c2, chi2d.sf(c2, 8)


def word(x, e, xp, ep):
    lo, hi = x - 2 * e, x + 2 * e
    if xp + 2 * ep < 0:
        return 'LESS THAN THE LAW'
    if lo > 1:
        return 'MORE THAN WHAT FELL IN'
    if lo > 0 and hi > 1:
        return 'FOLLOWS WHAT FELL IN'
    if lo > 0 and hi < 1:
        return 'BETWEEN THE TWO'
    if hi < 1 and lo < 0:
        return 'FOLLOWS THE KIND'
    return 'CANNOT TELL'


def judge(y, cov, lines, **kw):
    o = {}
    for f in FOOT:
        x, e, c, p = solve(y, cov, lines, f, '2.0', **kw)
        xp, ep, _, pp = solve(y, cov, lines, f, '1.15', **kw)
        w = word(x, e, xp, ep)
        o[f] = dict(x=x, err=e, chi2=c, chance=p, xp=xp, errp=ep, word=w + (' (LINES DO NOT FIT)' if p < .01 else ''))
    return o


# ------------------------------------------------------------------ checks
def twinjob(a):
    """offsets of simulated skies of the real size. kind 'link': colour link 0.5, all variants. 'random': no link."""
    si, kind, ids, nhost, mh = a
    t = load_simsample(si)
    share = blue_share(si)
    ys, rs, out = [], [], []
    if kind == 'link':
        labs = [label(t['m'], colour(t, share, .5, 100 * d + 5)) for d in range(NDRAW)]
        pools = [[np.where(l == k)[0] for k in range(NC)] for l in labs]
    else:
        bn = np.clip(((t['m'] - 10.3) / .05).astype(int), 0, 28)
        bn[(t['m'] < 10.3) | (t['m'] >= 11.7)] = -1
        pool = [np.where(bn == k)[0] for k in range(28)]
    S = []
    for i in ids:
        rng = np.random.default_rng(31000 + 100 * i + si)
        w = np.zeros(len(t['m']))
        if kind == 'link':
            q = i % NDRAW
            for k in range(NC):
                w += np.bincount(rng.choice(pools[q][k], int(nhost[k])), minlength=len(w))
            S.append(stats(t, labs[q], w))
        else:
            # hosts of the two colours drawn from the same simulated hosts, at the real numbers per 0.05 dex
            a_ = None
            for col in (0, 1):
                w = np.zeros(len(t['m']))
                for k in range(28):
                    w += np.bincount(rng.choice(pool[k], int(mh[col][k])), minlength=len(w)) if mh[col][k] else 0
                l = label(t['m'], np.full(len(w), col == 0))
                s = stats(t, l, w)
                a_ = s if a_ is None else tuple(p + r for p, r in zip(a_, s))
            S.append(a_)
    y, r, sr, K, co = offsets(*[np.stack([x[i] for x in S]) for i in range(4)])
    return si, kind, list(ids), y, r


def twins(kind, n, nhost, mh):
    fn = os.path.join(CACHE, 'twins_%s_%d.npz' % (kind, n))
    if not os.path.exists(fn):
        jobs = [(si, kind, [int(i) for i in c], nhost[si], mh[si]) for si in range(3) for c in np.array_split(np.arange(n), 4)]
        Y = np.empty((n, len(VARS), 9)); R_ = np.empty((n, 9))
        with get_context('spawn').Pool(4) as p:
            for si, _, ids, y, r in p.imap_unordered(twinjob, jobs):
                Y[ids, :, 3 * si:3 * si + 3] = y
                R_[ids, 3 * si:3 * si + 3] = r
        np.savez(fn, y=Y, r=R_)
    f = np.load(fn)
    return f['y'], f['r']


def shuffles(n=40, margin=.15, rmax=300., bw=.05):
    out = np.empty((n, 9))
    for si in range(3):
        t = prep(sky_table(si, margin), rmax)
        b = np.floor((t['m'] - 10.2) / bw).astype(int)
        S = []
        for i in range(n):
            rng = np.random.default_rng(500 + 10 * i + si)
            o1 = np.lexsort((rng.random(len(b)), b))
            o0 = np.argsort(b, kind='stable')
            q = np.empty(len(b), bool)
            q[o0] = t['q'][o1]
            S.append(stats(t, label(t['m'], ~q)))
        y = offsets(*[np.stack([x[i] for x in S]) for i in range(4)])[0]
        out[:, 3 * si:3 * si + 3] = y[:, 0]
    return out


# ------------------------------------------------------------------ main
class Tee:
    def __init__(self, fn):
        self.f = open(fn, 'w')

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        self.f.write(s + '\n')
        self.f.flush()


def fmt(v, d=3):
    return ' '.join('%+.*f' % (d, x) for x in np.ravel(v))


def main():
    P = Tee(os.path.join(HERE, 'second.out'))
    J = {}
    P('WFI2 second program, stage 1. a0 canonical %.4g, alt %.4g m/s^2' % tuple(A0[f] * 1e6 / 3.0856775814913673e19 for f in FOOT))
    P('simulated star mass that matches the companion cut: ' + ' '.join('%.3f' % sim_table(i, 0)['cut'] for i in range(3)) + '  (quoted 9.85 10.26 10.52)')

    # simulated lines first, no speed on the sky needed
    L = sim_lines()
    co = curve_coeffs(L)
    P('\nTHE SIMULATED LINES (offset y; nine classes near/far/deep x 3)')
    for i, s in enumerate(STR):
        k = slice(i * NDRAW, i * NDRAW + NDRAW)
        P(' link %.1f  ln ratio %s | IN %s' % (s, fmt(L['r'][0, k].mean(0), 2), fmt(L['y'][0, k, 0].mean(0))))
        P('           KIND canonical N2.0 %s | alt N2.0 %s' % (fmt(L['y'][0, k, 1].mean(0)), fmt(L['y'][0, k, 3].mean(0))))
    P(' own colours ln ratio %s | IN %s' % (fmt(L['r'][0, -1], 2), fmt(L['y'][0, -1, 0])))
    P('           KIND canonical N2.0 %s | alt N2.0 %s' % (fmt(L['y'][0, -1, 1]), fmt(L['y'][0, -1, 3])))

    # the real numbers of hosts (no speeds) for the twins
    nh, mh, rr = [], [], []
    for si in range(3):
        t = sky_table(si)
        l = label(t['m'], ~t['q'])
        nh.append(np.bincount(l[l >= 0], minlength=NC))
        b = np.floor((t['m'] - 10.3) / .05 + 1e-9).astype(int)
        mh.append([np.bincount(b[(b >= 0) & (b < 28) & c], minlength=28) for c in (~t['q'], t['q'])])
    P('\nblue hosts ' + ' | '.join(' '.join(str(x) for x in n[:3]) for n in nh) + '   quoted ' + str(QUOTED_HOSTS))

    # check 1
    P('\nCHECK 1: twins of the real size, link 0.5 (cov from 400 twins; 40 judged for the word, all 400 also printed)')
    ty, tr = twins('link', 400, nh, mh)
    ok1 = True
    J['check1'] = {}
    for f in FOOT:
        for truth in ('IN', 'KIND'):
            v = 0 if truth == 'IN' else VARS.index(f + '_2.0')
            cv = np.cov(ty[:, v].T)
            ws, xs, es = [], [], []
            for i in range(400):
                jj = judge(ty[i, v], cv, at(co, tr[i]))[f]
                ws.append(jj['word'].replace(' (LINES DO NOT FIT)', '')); xs.append(jj['x']); es.append(jj['err'])
            want, opp = ('FOLLOWS WHAT FELL IN', 'FOLLOWS THE KIND') if truth == 'IN' else ('FOLLOWS THE KIND', 'FOLLOWS WHAT FELL IN')
            a40, o40 = sum(w == want for w in ws[:40]), sum(w == opp for w in ws[:40])
            a4, o4 = sum(w == want for w in ws), sum(w == opp for w in ws)
            ok = a40 >= 32 and o40 <= 2
            ok1 &= ok
            P('  %-9s truth %-4s right word %d of 40, opposite %d of 40 (of 400: %d, %d)  mean x %.2f scatter %.2f mean err %.2f  %s' %
              (f, truth, a40, o40, a4, o4, np.mean(xs), np.std(xs), np.mean(es), 'pass' if ok else 'FAIL'))
            J['check1'][f + '_' + truth] = [a40, o40, a4, o4, float(np.mean(xs)), float(np.std(xs))]

    # check 2
    base = run_sky()
    w9 = 1 / np.diag(base['cov']); w9 /= w9.sum()
    sh = shuffles(40)
    mw = sh @ w9
    m0, sem = mw.mean(), mw.std(ddof=1) / np.sqrt(40)
    ok2a = abs(m0) < 3 * sem
    P('\nCHECK 2 as frozen: shuffled colours, weighted mean offset %+.4f +- %.4f (one shuffle scatters %.4f): %s' % (m0, sem, mw.std(ddof=1), 'pass' if ok2a else 'FAIL'))
    P('   by class ' + fmt(sh.mean(0)))
    ry, _ = twins('random', 200, nh, mh)
    rw = ry[:, 0] @ w9
    ok2 = abs(m0 - rw.mean()) < 2 * rw.std(ddof=1)
    P('CHECK 2 as in A1: 200 simulated skies, random colours: mean %+.4f sd %.4f; the sky is %.2f sd away: %s' % (rw.mean(), rw.std(ddof=1), (m0 - rw.mean()) / rw.std(ddof=1), 'pass' if ok2 else 'FAIL'))
    P('   the simulation by class ' + fmt(ry[:, 0].mean(0)))
    J['check2'] = dict(mean=float(m0), sem=float(sem), one=float(mw.std(ddof=1)), sim_mean=float(rw.mean()), sim_sd=float(rw.std(ddof=1)), sky_by_class=sh.mean(0).tolist())

    # the sky
    P('\nTHE SKY')
    for si, (n, *_r) in enumerate(SAMPLES):
        I = base['info'][si]
        P(' %s  class: hosts, net company, floor, pairs, speed (km/s) +- , flat share' % n)
        for k in range(NC):
            a, b = BLUE_BINS[k] if k < 3 else RED_BINS[k - 3]
            P('   %s %.2f-%.2f %6d %.3f %.3f %5d  %6.1f +- %4.1f  %.2f' % ('blue' if k < 3 else 'red ', a, b, I['n'][k], I['K'][k], I['floor'][k], I['pairs'][k], I['sig'][k], I['sig'][k] * I['err'][k], I['flat'][k]))
    P('\nCHECK 3: red classes on their own curve')
    for si in range(3):
        I = base['info'][si]
        u = np.arange(3, NC)[(I['K'][3:] > .02)]
        lx, ly, e = np.log(I['K'][u]), np.log(I['sig'][u]), I['err'][u]
        c = np.polyfit(lx, ly, 2, w=1 / e)
        c2 = (((ly - np.polyval(c, lx)) / e) ** 2).sum()
        P('   %s chi2 %.1f for %d, chance %.3f' % (SAMPLES[si][0], c2, len(u) - 3, chi2d.sf(c2, len(u) - 3)))
    P('CHECK 4: red classes, company and floor, sky against simulation (link 0.5)')
    for si in range(3):
        I = base['info'][si]
        P('   %s sky  K %s | floor %s' % (SAMPLES[si][0], fmt(I['K'][3:]), fmt(I['floor'][3:])))
        P('   %s sim  K %s | floor %s' % (SAMPLES[si][0], fmt(L['K'][si, 20:24, 3:].mean(0)), fmt(L['fl'][si, 20:24, 3:].mean(0))))
        P('   %s speeds of red classes: sky %s' % (SAMPLES[si][0], ' '.join('%.0f' % x for x in I['sig'][3:])))
        P('   %s                        sim %s' % (SAMPLES[si][0], ' '.join('%.0f' % x for x in L['sr'][si, 20:24].mean(0))))

    err = np.sqrt(np.diag(base['cov']))
    ln = at(co, base['r'])
    P('\nTHE NINE OFFSETS (ln speed minus red curve at the same company)')
    P(' class            ln ratio   offset +- err    IN      KIND can 2.0 / 1.15    KIND alt 2.0 / 1.15')
    for c in range(9):
        P(' %-4s %.1f-%.1f  %+.2f    %+.3f +- %.3f  %+.3f   %+.3f / %+.3f      %+.3f / %+.3f' % (
            SAMPLES[c // 3][0], *BLUE_BINS[c % 3], base['r'][c], base['y'][c], err[c], *ln[0, :, c]))
    P(' weighted mean offset %+.4f; mean IN line %+.4f; KIND can 2.0 %+.4f; alt 2.0 %+.4f' % (base['y'] @ w9, *(ln[0, [0, 1, 3]] @ w9)))
    rmin, rmax = L['r'][0, :-1].min(0), L['r'][0, :-1].max(0)
    P(' ln ratio reached by the links: from ' + fmt(rmin, 2) + ' to ' + fmt(rmax, 2))
    J['offsets'] = dict(y=base['y'].tolist(), err=err.tolist(), r=base['r'].tolist(), lines={v: ln[0, i].tolist() for i, v in enumerate(VARS)}, cov=base['cov'].tolist())

    def show(name, o):
        for f in FOOT:
            q = o[f]
            P(' %-22s %-9s x %+.2f +- %.2f   x\' %+.2f +- %.2f   chi2 %.1f chance %.3f  %s' % (name, f, q['x'], q['err'], q['xp'], q['errp'], q['chi2'], q['chance'], q['word']))
        J.setdefault('rows', {})[name] = o
    P('\nTHE SCALE')
    main_ = judge(base['y'], base['cov'], ln)
    show('main', main_)

    P('\nROWS')
    own = L['y'][:, -1]
    show('own colours', judge(base['y'], base['cov'], own))
    s = run_sky(margin=0.)
    show('margin 0', judge(s['y'], s['cov'], at(curve_coeffs(sim_lines(margin=0.)), s['r'])))
    s = run_sky(pure=True)
    show('purer colours', judge(s['y'], s['cov'], at(co, s['r'])))
    for d in (.1, -.1):
        s = run_sky(blue_shift=d)
        show('blue masses %+.1f' % d, judge(s['y'], s['cov'], at(co, s['r'])))
    s = run_sky(rmax=200.)
    show('pairs to 200 kpc', judge(s['y'], s['cov'], at(curve_coeffs(sim_lines(rmax=200.)), s['r'])))
    nsim = L['y'][:, :NDRAW, 0].mean(1)
    show('null taken out', judge(base['y'], base['cov'], ln, null_sky=sh.mean(0), null_sim=nsim))
    P('   null of the simulation (link 0, four draws) ' + fmt(nsim[0]))
    opp = {'FOLLOWS WHAT FELL IN': 'FOLLOWS THE KIND', 'FOLLOWS THE KIND': 'FOLLOWS WHAT FELL IN'}
    P('\nWORDS')
    for f in FOOT:
        w = main_[f]['word']
        fr = [n for n, o in J['rows'].items() if o[f]['word'].split(' (')[0] == opp.get(w.split(' (')[0], '-')]
        we = [n for n, o in J['rows'].items() if o[f]['word'] != w]
        if not (ok1 and ok2):
            w = 'NOT EVALUABLE; without the checks: ' + w
        P(' %-9s %s%s; rows with another word: %s' % (f, w, ' [FRAGILE: %s]' % ', '.join(fr) if fr else '', ', '.join(we) or 'none'))
    P(' check 1 %s, check 2 frozen %s, check 2 A1 %s' % (ok1, ok2a, ok2))
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')
    json.dump(J, open(os.path.join(HERE, 'second.json'), 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
