"""Clean-up and slope of the discs. Used by s_5 (controls), s_6 (real numbers, rows), s_7 (attacks)."""
from s_3_tools import *
SETS = ('one', 'edge', 'cf4')

def load(mapname='map.npz'):
    d = pd.read_csv(os.path.join(ROOT, '_external_data/kmp3/fresh.csv'))
    d['cmb'] = to_cmb(d.ra, d.dec, d.cz); d['Dz'] = d.cmb / 70
    d = d[(d.Dz > 20) & (d.Dz < 120)].reset_index(drop=True)
    d['Dm'], d['wid'] = Map(mapname).distance(d.ra, d.dec, d.cmb)
    g = d.set.map({s: i for i, s in enumerate(SETS)}).values
    d['y'], d['N'] = crowd(d.ra.values, d.dec.values, d.Dz.values, d.cz.values, g)
    d['lone'] = lone(d.ra.values, d.dec.values, d.Dz.values, d.cz.values, (d.lms + 2 * np.log10(d.Dz / d.D)).values)
    d['cube'] = cubes(d.ra.values, d.dec.values, d.Dz.values)
    return d

def terms(q, mb, x, D, bare=None, wbare=True):
    n = len(q); T = []; b = np.clip(((mb - 9) / 0.25).astype(int), 0, 9)
    for k in range(10):
        o = b == k
        if o.sum() == 0: continue
        T.append(o * 1.)
        if o.sum() >= 60: T.append(o * (mb - 9.125 - 0.25 * k) * 4)
    l = np.log10(D) - 1.85; i = (q.inc.values - 70) / 15; s = q.dec.values > 32.375
    T += [x, x * x, i, i * i, l * 5, (l * 5) ** 2, (l * 5) ** 3]
    if min(s.sum(), (~s).sum()) >= 30: T.append(s * 1.)
    if bare is not None:
        z = np.log10(q.d26.values * bare) - 2; T += [z, z * z]
        if wbare: h = np.clip(np.log10(q.W20.values / q.W50.values), 0, 0.6); T += [h, h * h]
    # ten steps of D and side of the sky
    r = np.argsort(np.argsort(D)); g = (r * 10 // n) * 2 + s
    return np.stack(T, 1), b, np.unique(g, return_inverse=True)[1]

def robust(T, e):
    w = np.ones(len(e))
    for k in range(40):
        c = np.linalg.lstsq(T * w[:, None] ** .5, e * w ** .5, rcond=None)[0]; r = e - T @ c
        s = 1.4826 * np.median(np.abs(r - np.median(r))); wn = np.minimum(1, 1.5 * s / np.maximum(np.abs(r), 1e-9))
        if np.abs(wn - w).max() < 1e-4: break
        w = wn
    return r

def clean(P, e):
    """miss -> u: leftover over the spread of its mass step (whole set when under 20 discs), pulled in, group means out."""
    r = robust(P['T'], e); sp = np.empty(len(e)); mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
    for k in np.unique(P['b']):
        o = P['b'] == k; sp[o] = mad(r[o]) if o.sum() >= 20 else mad(r)
    u = np.clip(r / sp, -3, 3); g = P['g']; u = u - (np.bincount(g, u) / np.bincount(g))[g]
    return u, sp, r

def fitq(P, u, sp, sel=None, y=None, stats=False):
    """u = q (S/sp) y + m (S/sp) + terms/sp + group levels. sel: which discs. Returns q and pieces per cube."""
    y = P['y'] if y is None else y; f = P['S'] / sp; g = P['g']
    A = np.c_[f * y, f, P['T'] / sp[:, None], np.eye(g.max() + 1)[g]]
    if sel is not None: A, uu, cu = A[sel], u[sel], P['cube'][sel]
    else: uu, cu = u, P['cube']
    if not stats: return np.linalg.lstsq(A, uu, rcond=None)[0][0]
    # take all but the first out once, then sums per cube with the whole system for redraws
    return A, uu, cu

def redraw(As, ncube, rng, nb=300):
    """Cubes drawn again, common to the sets. As: list of (A, u, cube). Returns nb x sets slopes."""
    out = np.empty((nb, len(As))); draws = [np.bincount(rng.integers(0, ncube, ncube), minlength=ncube) for _ in range(nb)]
    for j, (A, u, c) in enumerate(As):
        for i, w in enumerate(draws):
            W = w[c].astype(float); M = A * W[:, None]
            out[i, j] = np.linalg.lstsq(M.T @ A, M.T @ u, rcond=1e-10)[0][0]
    return out

def prepare(d, a0, Dcol='Dm', width=None, bare=False, keep=None, sets=SETS, ycol='y'):
    P = {}
    for s in sets:
        q = d[(d.set == s) & (True if keep is None else keep)]
        D = q[Dcol].values; e, S, mb, x, lms = reading(q, D, a0, width); o = (mb > 9) & (mb < 11.5) & np.isfinite(e)
        q = q[o]; e, S, mb, x = e[o], S[o], mb[o], x[o]
        T, b, g = terms(q, mb, x, q.Dz.values, D[o] if bare else None, s != 'cf4')
        P[s] = dict(T=T, b=b, g=g, S=S, e=e, y=q[ycol].values, cube=q.cube.values, lone=q.lone.values, q=q, mb=mb, x=x)
    return P

def shuffle(u, g, rng):
    o1 = np.lexsort((rng.random(len(u)), g)); o2 = np.lexsort((np.arange(len(u)), g)); v = np.empty(len(u)); v[o2] = u[o1]; return v

def run(P, rng, lone_only=False, nb=300, ns=200):
    """Slope of each set and joined, with errors (the larger of cubes and shuffles)."""
    As, q, sh = [], [], []; nc = 1 + max(p['cube'].max() for p in P.values()); n = []
    for p in P.values():
        u, sp, _ = clean(p, p['e']); sel = p['lone'] if lone_only else np.ones(len(u), bool)
        A, uu, c = fitq(p, u, sp, sel, stats=True); H = np.linalg.pinv(A)[0]
        q.append(H @ uu); sh.append([H @ shuffle(u, p['g'], rng)[sel] for _ in range(ns)]); As.append((A, uu, c)); n.append(sel.sum())
    q = np.array(q); sh = np.array(sh).T; bo = redraw(As, nc, rng, nb)
    rob = lambda v: 1.4826 * np.median(np.abs(v - np.median(v, 0)), 0)
    e = np.maximum(rob(bo), sh.std(0)); w = 1 / e ** 2; w /= w.sum()
    return dict(q=q, e=e, n=n, joint=q @ w, ejoint=max(rob(bo @ w), (sh @ w).std()), ecube=rob(bo @ w), eshuf=(sh @ w).std(), w=w)

def show(tag, r, sets):
    s = '  '.join('%s %+.3f +- %.3f (%d)' % (k, a, b, n) for k, a, b, n in zip(sets, r['q'], r['e'], r['n']))
    return '%-34s JOINED %+.4f +- %.4f | %s' % (tag, r['joint'], r['ejoint'], s)
