"""XCS1 amendment A1, blind second program. Usage: python3 blind_wide.py sample | planted | real | extra"""
import sys
from blind_xcs1 import *
F_A3 = os.path.join(REPO, 'real_research', 'data', 'atlas3d_fj_table.tsv')


def key(name):
    """'NGC0448' and 'NGC 448' give NGC448; letters after the number are kept"""
    s = name.replace(' ', '').upper(); i = 0
    while i < len(s) and not s[i].isdigit():
        i += 1
    return s[:i] + s[i:].lstrip('0')


def wide():
    L = [x.rstrip('\n').split('\t') for x in open(F_A3) if not x.startswith('#') and x.strip()]
    A = {key(p[0]): dict(zip(L[0], p)) for p in L[1:]}
    old = {key(s['name']): s for s in sample()}; S = []
    for r in table()[0]:
        k = key(r['name']); a, o = A.get(k), old.get(k)
        if a is None and o is None:
            continue
        d = dict(r, new=o is None, va=np.nan, Da=np.nan, K=np.nan, virgo=False, vo=np.nan if o is None else o['v'])
        if a is not None:
            d.update(va=10**float(a['logsig_e']), Da=float(a['Dist_Mpc']), K=float(a['KMAG']), virgo=float(a['Virgo']) == 1)
        d['v'] = d['vo'] if a is None else d['va']; S.append(d)
    return S


def get(S, *k):
    return [np.array([s[q] for s in S]) for q in k]


def w_sample():
    S = wide(); lim, new, va, vo, lb, v, D, Da, vir = get(S, 'lim', 'new', 'va', 'vo', 'lb', 'v', 'D', 'Da', 'virgo'); at = np.isfinite(va)
    print('SAMPLE %d galaxies, %d detected, %d limits; ATLAS3D speeds %d; Virgo %d' % (len(S), (~lim).sum(), lim.sum(), at.sum(), vir.sum()))
    print('new against the 46: %d, %d detected, %d limits' % (new.sum(), (new & ~lim).sum(), (new & lim).sum()))
    b = at & np.isfinite(vo); q = np.log10(va[b]/vo[b])
    print('both speeds: %d, ATLAS3D over other, median %.3f, scatter %.3f dex' % (b.sum(), np.median(va[b]/vo[b]), q.std()))
    q = np.log10(Da[at]/D[at]); i = np.abs(q).argmax()
    print('ATLAS3D distance over X-ray table distance: median %.2f, scatter %.2f dex, largest %.2f dex' % (10**np.median(q), q.std(), q[i]))
    lv = np.log10(v); p = np.polyfit(lb, lv, 1)
    print('corr(log v, log LB) %.2f; scatter of log v at equal starlight %.3f' % (np.corrcoef(lv, lb)[0, 1], (lv-np.polyval(p, lb)).std()))


def w_planted():
    rng = np.random.default_rng(2212); S = wide(); lb, v, lx, lim, D = get(S, 'lb', 'v', 'lx', 'lim', 'D'); X = design(lb, v)
    for c in (0., 3.8, 6.6):
        Y, L = plant(lb, v, lx, lim, D, c, 2.07, rng, 400, 'depth', 0.75)
        m, s, l, h = summ(gibbs(X, Y, L, rng, 1200)[:, :, 2]); w = [word(p, q) for p, q in zip(m, s)]
        print('c=%.1f: mean %.2f, spread %.2f, mean error %.2f, 1 sigma covers %.1f%%, 95%% covers %.1f%%, limits %.1f | '
              % (c, m.mean(), m.std(), s.mean(), 100*np.mean(abs(m-c) < s), 100*np.mean((l < c) & (h > c)), L.sum(1).mean())
              + ', '.join('%s %.1f%%' % (k, w.count(k)/4) for k in WORDS), flush=True)
    lv = np.log10(v); tr = np.polyval(np.polyfit(lb, lv, 1), lb); r = []
    for _ in range(60):
        d = gibbs(design(lb, 10**(tr+rng.permutation(lv-tr))), lx[None], lim[None], rng, 1500); r.append(np.median(d[:, 0, 2]))
    print('speed beyond its trend shuffled, 60 times: mean c %.2f +- %.2f' % (np.mean(r), np.std(r)/60**.5))


def w_real():
    S = wide(); lb, v, lx, lim, D, T, new, va, Da, K, vir, vo = get(S, 'lb', 'v', 'lx', 'lim', 'D', 'T', 'new', 'va', 'Da', 'K', 'virgo', 'vo')
    n = len(S); at = np.isfinite(va); g = chains(design(lb, v), lx, lim, nit=10000); cs = g[:, :, 2].mean(0).std(); g = g.reshape(-1, 4)
    for k, i in (('a', 0), ('b', 1), ('c', 2), ('scatter', 3)):
        print('%s = %.2f +- %.2f, 95%% %.2f to %.2f' % (k, *summ(g[:, i])))
    q0 = summ(g[:, 2]); w0 = word(*q0[:2]); print('chains differ by %.3f; c - 2 sigma %.2f, c + 2 sigma %.2f; WORD: %s' % (cs, q0[0]-2*q0[1], q0[0]+2*q0[1], w0))
    print('EXTRA: probability c > 0: %.4f, c > 3.8: %.4f, c > 6.6: %.5f' % tuple((g[:, 2] > x).mean() for x in (0, 3.8, 6.6)))

    def row(t, k=None, y=lx, L=lim, extra=None, x=lb):
        k = np.ones(n, bool) if k is None else k
        d = chains(design(x[k], v[k], None if extra is None else extra[k]), y[k], L[k], nit=4000)
        q = summ(d[:, :, 2].ravel()); w = word(*q[:2])
        print('%-44s n %3d (%2d limits) c = %.2f +- %.2f (%.2f to %.2f) b = %.2f %s%s' % (t, k.sum(), L[k].sum(), *q,
              np.median(d[:, :, 1]), w, '' if w == w0 else '  <-- CHANGES'), flush=True)
    print('ROWS OF THE AMENDMENT')
    row('new galaxies alone', new); row('Virgo left out', ~vir); row('ATLAS3D speeds only', at)
    row('near infrared, ATLAS3D distances', at, y=lx+2*np.log10(np.where(at, Da, D)/D), x=-0.4*(K-3.28))
    print('ROWS OF THE CRITERIA')
    row('detections only', ~lim)
    tot = 10**lx; left = tot - 10**(29.5+lb); small = left < 0.1*tot; ly = np.log10(np.maximum(left, 0.1*tot))
    print('detections turned into limits by taking the stars off: %d' % (small & ~lim).sum())
    row('stars off, new limit = tenth of total', y=ly, L=lim | small)
    row('stars off, new limit = the total', y=np.where(small, lx, ly), L=lim | small)
    row('log distance term', extra=np.log10(D)-np.log10(D).mean())
    row('log LX above 42.5 out', lx <= 42.5); row('type -3 and earlier', T <= -3); row('log LB above 10', lb > 10)
    old = np.array([np.isfinite(s['vo']) for s in S]); sd = {s['name'] for s in sample() if s['src'] == 'SDSS'}
    row('SDSS speeds only (those used in A1)', np.array([s['name'] in sd for s in S]) & ~at)
    k = np.array([s['name'] in sd for s in S]) & old; keep = v.copy(); v[k] = vo[k]
    row('SDSS speeds only (SDSS value used)', k); v[:] = keep


def w_extra():
    from scipy.optimize import minimize
    S = wide(); lb, v, lx, lim, D = get(S, 'lb', 'v', 'lx', 'lim', 'D'); n = len(S); X = design(lb, v); c0 = None; inf = []
    c0, s0 = summ(chains(X, lx, lim, nit=10000)[:, :, 2].ravel())[:2]; w0 = word(c0, s0)
    for bf in (0., 1., 1.5, 2., 2.5, 3.):
        q = summ(chains(X[:, [0, 2]], lx-bf*X[:, 1], lim, 6, 3000)[:, :, 1].ravel())
        print('b held at %.1f: c = %.2f +- %.2f %s' % (bf, q[0], q[1], word(*q[:2])))

    def nll(p, y, L, A, off):
        s = np.exp(p[-1]); r = (y - off - A @ p[:-1])/s
        return -np.sum(np.where(L, np.log(np.maximum(ndtr(r), 1e-300)), -0.5*r*r - p[-1]))
    opt = dict(maxiter=5000, xatol=1e-5, fatol=1e-8); full = minimize(nll, [41, 2, 1, -.3], args=(lx, lim, X, 0.), method='Nelder-Mead', options=opt)
    gc = np.arange(-4, 9.01, 0.1)
    f = np.array([minimize(nll, [41, 2, -.3], args=(lx, lim, X[:, :2], c*X[:, 2]), method='Nelder-Mead', options=opt).fun for c in gc])
    a1 = gc[f < full.fun+.5]; a2 = gc[f < full.fun+1.92]
    print('direct likelihood: best c %.2f, 1 sigma %.1f to %.1f, 95%% %.1f to %.1f' % (full.x[2], a1[0], a1[-1], a2[0], a2[-1]))
    for i in range(n):
        k = np.arange(n) != i
        inf.append(minimize(nll, full.x, args=(lx[k], lim[k], X[k], 0.), method='Nelder-Mead', options=opt).x[2]-full.x[2])
    order = np.argsort(-np.abs(inf))[:3]
    for i in order:
        k = np.arange(n) != i; q = summ(chains(X[k], lx[k], lim[k], nit=5000)[:, :, 2].ravel()); w = word(*q[:2])
        print('without %s (v %.0f, LB %.2f, LX %s%.2f, D %.0f): c = %.2f +- %.2f %s%s' % (S[i]['name'], v[i], lb[i], '<' if lim[i] else '', lx[i], D[i], q[0], q[1], w, '' if w == w0 else '  <-- CHANGES'))
    k = np.ones(n, bool); k[order] = False; q = summ(chains(X[k], lx[k], lim[k], nit=5000)[:, :, 2].ravel())
    print('without all three: c = %.2f +- %.2f %s' % (q[0], q[1], word(*q[:2])))


if __name__ == '__main__':
    dict(sample=w_sample, planted=w_planted, real=w_real, extra=w_extra)[sys.argv[1]]()
