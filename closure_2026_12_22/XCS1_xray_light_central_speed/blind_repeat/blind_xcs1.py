"""XCS1, blind second program. Usage: python3 blind_xcs1.py sample | planted | real | after
Regression with upper limits by data augmentation (Gibbs chain, flat priors on a, b, c and scatter)."""
import os, sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')
import numpy as np
from scipy.special import ndtr, ndtri
from scipy.spatial import cKDTree
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
EXT = os.path.join(os.path.dirname(REPO), '_external_data')
F_OS = os.path.join(EXT, 'osullivan2001_lx', 'osullivan2001_table3.tsv')
F_WI = os.path.join(EXT, 'sdss_wisconsin_pca', 'wisconsin_pca_bc03-26.fits.gz')
F_MA = os.path.join(REPO, '_external_data', 'lam1_dynpop_2026_11_03', 'SDSSDR17_MaNGA_JAM_v2.fits')
CKMS = 299792.458
# The criteria do not name H0. 70 returns their own count of 46 galaxies; 75 lets in two more (run as a stress row).
# Fixed before the real slope was read.
np.seterr(divide='ignore', over='ignore', invalid='ignore')   # false alarms of the matrix library; draws are checked below
WORDS = ('CLIMBS AS NEEDED', 'CLIMBS TOO LITTLE', 'DOES NOT CLIMB', 'CANNOT TELL')


def table():
    rows, k, seen = [], 0, set()
    for line in open(F_OS):
        if line.startswith('#') or not line.strip():
            continue
        k += 1
        if k <= 3:
            continue
        p = line.rstrip('\n').split('\t')
        try:
            rows.append(dict(name=p[1].strip(), D=float(p[2]), lb=float(p[3]), lim=p[5].strip() == '<', lx=float(p[6]),
                             T=float(p[8]) if p[8].strip() else np.nan, ra=float(p[11]), dec=float(p[12])))
        except ValueError:
            print('row not usable:', p[:9])
    out = []
    for r in rows:
        key = (round(r['ra'], 4), round(r['dec'], 4))
        if key not in seen:
            seen.add(key); out.append(r)
    return out, len(rows)


def unit(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]


def near(r, tree, rad):
    """indices within rad arcsec, nearest first"""
    u = unit([r['ra']], [r['dec']])[0]
    i = tree.query_ball_point(u, 2*np.sin(np.radians(rad/3600)/2))
    return sorted(i, key=lambda j: ((tree.data[j]-u)**2).sum())


_CAT = {}


def cats():
    if not _CAT:
        w = fits.open(F_WI)[1].data; m = fits.open(F_MA)[1].data
        wr, wd, wz, wv = [np.asarray(w[c], float) for c in ('RA', 'DEC', 'Z', 'VDISP_MEDIAN')]
        ok = (np.asarray(w['WARNING']) == 0) & np.isfinite(wv) & (wv > 0)
        mr, md, mz, mv = [np.asarray(m[c], float) for c in ('obj_ra', 'obj_dec', 'z', 'Sigma_Re')]
        _CAT.update(wz=wz[ok], wv=wv[ok], tw=cKDTree(unit(wr[ok], wd[ok])), mz=mz, mv=mv, tm=cKDTree(unit(mr, md)))
    return _CAT


def sample(H0=70., verbose=False, manga_z=False):
    rows, nr = table(); C = cats(); S, rej = [], []
    near_ok = lambda z, D: abs(CKMS*z/H0 - D) <= 0.35*D + 5
    for r in rows:
        i = near(r, C['tw'], 5.)
        good = [j for j in i if near_ok(C['wz'][j], r['D'])]
        rej += [(r['name'], r['D'], round(CKMS*C['wz'][j]/H0, 1)) for j in i if j not in good]
        if good:
            S.append(dict(r, v=C['wv'][good[0]], src='SDSS')); continue
        i = [j for j in near(r, C['tm'], 8.) if np.isfinite(C['mv'][j]) and C['mv'][j] > 0]
        if manga_z:
            i = [j for j in i if near_ok(C['mz'][j], r['D'])]
        if i:
            S.append(dict(r, v=C['mv'][i[0]], src='MaNGA', zD=round(CKMS*C['mz'][i[0]]/H0, 1)))
    if verbose:
        print('table rows %d, one per position %d' % (nr, len(rows)))
        print('SDSS matches refused by the redshift distance (name, D, redshift distance):', rej)
        print('MaNGA rows (name, D, redshift distance):', [(s['name'], s['D'], s['zD']) for s in S if s['src'] == 'MaNGA'])
    return S


def cols(S):
    return [np.array([s[k] for s in S]) for k in ('lb', 'v', 'lx', 'lim', 'D', 'T')]


def gibbs(X, Y, L, rng, nit=1500, burn=300):
    """X (n,p); Y (m,n) values or limits; L (m,n) True where limit. Draws (kept, m, p+1), last column = scatter."""
    m, n = Y.shape; p = X.shape[1]
    G = np.linalg.inv(X.T @ X); H = G @ X.T; C = np.linalg.cholesky(G)
    Z = Y - 0.3*L; out = np.empty((nit-burn, m, p+1))
    for t in range(nit):
        bh = Z @ H.T; res = Z - bh @ X.T
        s = np.sqrt((res**2).sum(1)/rng.chisquare(n-p-1, m))      # flat prior in the scatter
        be = bh + s[:, None]*(rng.standard_normal((m, p)) @ C.T)
        mu = be @ X.T; q = ndtr((Y-mu)/s[:, None])
        zz = mu + s[:, None]*ndtri(np.clip(rng.random((m, n))*q, 1e-300, 1-1e-16))
        Z = np.where(L, np.minimum(zz, Y), Y)
        if t >= burn:
            out[t-burn, :, :p] = be; out[t-burn, :, p] = s
    assert np.isfinite(out).all()
    return out


def design(lb, v, extra=None):
    X = [np.ones(len(lb)), lb-10.5, np.log10(v)-2.3]
    if extra is not None:
        X.append(extra)
    return np.array(X).T


def word(c, s, line=3.8):
    lo, hi = c-2*s, c+2*s
    if lo > 0:
        return WORDS[0] if hi > line else WORDS[1]
    return WORDS[3] if hi > line else WORDS[2]


def summ(d):
    """median, half of the 16 to 84 per cent range, 2.5 and 97.5 per cent points"""
    q = np.percentile(d, [2.5, 16, 50, 84, 97.5], axis=0)
    return q[2], (q[3]-q[1])/2, q[0], q[4]


def plant(lb, v, lx, lim, D, c, b, rng, m, mode, sig=0.5):
    """depth: every galaxy has an observing limit: the real one if it is a limit, else a flux limit drawn from the
    real limits, never above the measured brightness. A planted value below it is reported as a limit.
    flags: the very same galaxies stay limits; the limit lies above the planted value by a random amount."""
    n = len(lb); base = b*(lb-10.5) + c*(np.log10(v)-2.3); e = rng.normal(0, sig, (m, n))
    if mode == 'flags':
        t = 40.8 + base + e
        return np.where(lim, t+np.abs(rng.normal(0, 0.5, (m, n))), t), np.broadcast_to(lim, (m, n))
    fl = (lx-2*np.log10(D))[lim]
    dep = np.where(lim, lx, np.minimum(rng.choice(fl, (m, n)) + 2*np.log10(D), lx))
    lo, hi = 35., 46.
    for _ in range(50):                      # zero point chosen so that the mean number of limits is the real one
        a = (lo+hi)/2
        if (a+base+e < dep).sum(1).mean() > lim.sum():
            lo = a
        else:
            hi = a
    t = a+base+e; L = t < dep
    return np.where(L, dep, t), L


def do_sample():
    S = sample(verbose=True); lb, v, lx, lim, D, T = cols(S); src = [s['src'] for s in S]
    print('SAMPLE %d galaxies, %d detections, %d upper limits; SDSS %d, MaNGA %d'
          % (len(S), (~lim).sum(), lim.sum(), src.count('SDSS'), src.count('MaNGA')))
    print('v 5 to 95 per cent: %.0f to %.0f km/s; log LB %.2f to %.2f' % (*np.percentile(v, [5, 95]), lb.min(), lb.max()))
    for H in (72, 75):
        print('with H0 %g: %d galaxies' % (H, len(sample(H))))
    print('with the redshift condition also on MaNGA: %d' % len(sample(manga_z=True)))


def do_planted():
    rng = np.random.default_rng(1222); S = sample(); lb, v, lx, lim, D, T = cols(S); X = design(lb, v)
    la, _, lxa, lma, _, _ = cols([dict(r, v=1.) for r in table()[0]])
    q = summ(gibbs(np.c_[np.ones(len(la)), la-10.5], lxa[None], lma[None], rng, 3000)[:, 0, 1]); b0 = q[0]
    print('KA2 whole table (%d, %d limits), no v: b = %.2f +- %.2f' % (len(la), lma.sum(), q[0], q[1]))
    M = 400
    for mode in ('depth', 'flags'):
        for c in (0., 3.8, 6.6):
            Y, L = plant(lb, v, lx, lim, D, c, b0, rng, M, mode)
            m, s, l, h = summ(gibbs(X, Y, L, rng, 1500)[:, :, 2]); w = [word(a, b) for a, b in zip(m, s)]
            print('%s c=%.1f: mean %.2f, spread %.2f, mean error %.2f, 1 sigma covers %.1f%%, 95%% range covers %.1f%%, limits %.1f'
                  % (mode, c, m.mean(), m.std(), s.mean(), 100*np.mean(abs(m-c) < s), 100*np.mean((l < c) & (h > c)), L.sum(1).mean()))
            print('     words: ' + ', '.join('%s %.1f%%' % (k, 100*w.count(k)/M) for k in WORDS), flush=True)


def chains(X, y, L, seed=5, nit=20000):
    return gibbs(X, np.tile(y, (4, 1)), np.tile(L, (4, 1)), np.random.default_rng(seed), nit, 1000)


def do_real():
    S = sample(); lb, v, lx, lim, D, T = cols(S); n = len(S)
    src = np.array([s['src'] for s in S]); nm = [s['name'] for s in S]
    g = chains(design(lb, v), lx, lim); cs = g[:, :, 2].mean(0).std(); g = g.reshape(-1, 4)
    c0, s0 = summ(g[:, 2])[:2]; w0 = word(c0, s0)
    for k, i in (('a', 0), ('b', 1), ('c', 2), ('scatter', 3)):
        print('%s = %.2f +- %.2f, 95%% %.2f to %.2f' % (k, *summ(g[:, i])))
    print('chains differ by %.3f; share of draws with c > 0: %.4f, c > 3.8: %.3f' % (cs, (g[:, 2] > 0).mean(), (g[:, 2] > 3.8).mean()))
    print('WORD:', w0)

    def row(t, k=None, y=lx, L=lim, extra=None):
        k = np.ones(n, bool) if k is None else k
        d = chains(design(lb[k], v[k], None if extra is None else extra[k]), y[k], L[k], nit=10000)
        q = summ(d[:, :, 2].ravel()); w = word(*q[:2])
        print('%-44s n %2d (%2d limits) c = %.2f +- %.2f (%.2f to %.2f) %s%s'
              % (t, k.sum(), L[k].sum(), *q, w, '' if w == w0 else '  <-- CHANGES'), flush=True)
    print('STRESS ROWS')
    row('detections only', ~lim)
    tot = 10**lx; left = tot - 10**(29.5+lb); small = left < 0.1*tot; ly = np.log10(np.maximum(left, 0.1*tot))
    row('stars off, new limit = tenth of total', y=ly, L=lim | small)
    row('stars off, new limit = the total', y=np.where(small, lx, ly), L=lim | small)
    row('log distance term', extra=np.log10(D)-np.log10(D).mean())
    row('log LX above 42.5 out', lx <= 42.5)
    row('type -3 and earlier', T <= -3)
    row('log LB above 10', lb > 10)
    row('SDSS speeds only', src == 'SDSS')
    S5 = sample(75.); q5 = cols(S5)
    print('H0 75 adds:', [(s['name'], round(s['v']), s['lb'], '<' if s['lim'] else '', s['lx']) for s in S5 if s['name'] not in nm])
    q = summ(chains(design(q5[0], q5[1]), q5[2], q5[3], nit=10000)[:, :, 2].ravel()); w = word(*q[:2])
    print('H0 75, not in the criteria: n %d c = %.2f +- %.2f (%.2f to %.2f) %s%s' % (len(S5), *q, w, '' if w == w0 else '  <-- CHANGES'))
    inf = []
    for i in range(n):
        k = np.arange(n) != i
        inf.append(np.median(chains(design(lb[k], v[k]), lx[k], lim[k], nit=5000)[:, :, 2]) - c0)
    print('the three that move c most, each left out alone:')
    for i in np.argsort(-np.abs(inf))[:3]:
        row('%s v %.0f LB %.2f LX %s%.2f D %.0f' % (nm[i], v[i], lb[i], '<' if lim[i] else '', lx[i], D[i]), np.arange(n) != i)
    print('EXTRA, not in the criteria')
    lv = np.log10(v)-2.3; r = np.corrcoef(lv, lb)[0, 1]
    print('corr(log v, log LB) %.2f; error on c grows by %.2f from it; corr of b and c in the fit %.2f; log LB climbs %.2f per dex of v'
          % (r, (1-r*r)**-0.5, np.corrcoef(g[:, 1], g[:, 2])[0, 1], np.polyfit(lv, lb, 1)[0]))
    X = np.c_[np.ones(n), lv]
    for bf in (0., 1., 1.5, 2., 2.5, 3.):
        q = summ(chains(X, lx-bf*(lb-10.5), lim, 6, 10000)[:, :, 1].ravel())
        print('b held at %.1f%s: c = %.2f +- %.2f %s' % (bf, ' (starlight ignored)' if bf == 0 else '', q[0], q[1], word(*q[:2])))


def do_after():
    """Added after the real slope was read: planted tests at the real scatter, and a direct likelihood curve in c."""
    from scipy.optimize import minimize
    S = sample(); lb, v, lx, lim, D, T = cols(S); X = design(lb, v); rng = np.random.default_rng(77)
    for c in (0., 3.8, 6.6):
        Y, L = plant(lb, v, lx, lim, D, c, 2.07, rng, 400, 'depth', 0.84)
        m, s, l, h = summ(gibbs(X, Y, L, rng, 1500)[:, :, 2]); w = [word(p, q) for p, q in zip(m, s)]
        print('scatter 0.84, c=%.1f: mean %.2f, spread %.2f, mean error %.2f, 1 sigma covers %.1f%% | ' % (c, m.mean(), m.std(), s.mean(),
              100*np.mean(abs(m-c) < s)) + ', '.join('%s %.1f%%' % (k, w.count(k)/4) for k in WORDS))

    def nll(p, c):
        s = np.exp(p[2]); r = (lx - p[0] - p[1]*X[:, 1] - c*X[:, 2])/s
        return -np.sum(np.where(lim, np.log(np.maximum(ndtr(r), 1e-300)), -0.5*r*r - np.log(s)))
    gc = np.arange(-6, 9.01, 0.1)
    f = np.array([minimize(nll, [40.9, 2.2, -0.2], args=(c,), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8)).fun for c in gc])
    i = f.argmin(); in1 = gc[f < f[i]+0.5]; in2 = gc[f < f[i]+1.92]
    print('direct likelihood curve: best c = %.1f, 1 sigma %.1f to %.1f, 95%% %.1f to %.1f' % (gc[i], in1[0], in1[-1], in2[0], in2[-1]))


if __name__ == '__main__':
    dict(sample=do_sample, planted=do_planted, real=do_real, after=do_after)[sys.argv[1]]()
