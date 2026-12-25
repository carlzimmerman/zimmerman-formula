"""Made-up tables and skies, kept on disk; three processes at most."""
from common import *
import sky, fit
from multiprocessing import Pool

def _one(a):
    p, shape, foot, beta, h, seed, errf, vary, quiet = a
    rng = np.random.default_rng(seed); sh = sky.drawn(shape, rng) if vary else shape
    return sky.pick(p, sh, foot, beta, h, rng, errf=errf, quiet=quiet)

def make(tag, p, shape, foot, beta, h, n, seed, errf=1., vary=True, quiet=False):
    """n skies: arrays x, q [sky, pair]"""
    f = BIG + '/sky_%s_%s_b%g.npz' % (tag, foot, beta)
    if os.path.exists(f):
        z = np.load(f)
        if len(z['x']) == n and abs(float(z['h']) - h) < 1e-9: return z['x'], z['q']
    with Pool(3) as P:
        r = P.map(_one, [(p, shape, foot, beta, h, [seed, i], errf, vary, quiet) for i in range(n)], chunksize=2)
    x = np.array([a[0] for a in r]); q = np.array([a[1] for a in r])
    np.savez(f, x=x.astype(np.float32), q=q.astype(np.float32), h=h); return x, q

def _tab(a): return sky.table(*a)
def tables(tag, p, shape, errf=1., quiet=False, k=1600):
    f = BIG + '/table_%s.npy' % tag
    if os.path.exists(f): return np.load(f)
    n = len(p['sep']); cuts = np.array_split(np.arange(n), 12)
    with Pool(3) as P:
        r = P.map(_tab, [(sky.sub(p, c), shape, [77, i], k, errf, quiet) for i, c in enumerate(cuts)], chunksize=1)
    H = np.concatenate(r, 3); np.save(f, H); return H

def _fit(a): return fit.fit(*a)
def fits(CT, st, xs, w=None, m=None):
    """fit many readings (rows of xs) against one stack; m: which pairs"""
    m = np.ones(len(st), bool) if m is None else m; w = None if w is None else w[m]
    jobs = [(CT, fit.count(np.log(x[m]), st[m], w)) for x in xs]
    if len(jobs) < 4: return np.array([_fit(j) for j in jobs])
    with Pool(3) as P: return np.array(P.map(_fit, jobs, chunksize=4))
def span(v): return (np.percentile(v, 84) - np.percentile(v, 16))/2
