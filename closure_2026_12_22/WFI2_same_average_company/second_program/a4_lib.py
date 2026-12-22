"""WFI2 addendum A4, second program: engine. Speeds and places of the companions together (18 numbers).
Written from ADDENDUM_A4.md alone. A 'world' says how blue hosts are chosen (halo mass m, low concentration a, recent growth b)
and how fast companions inside their halos move (as simulated, on the law, or in a halo with less mass)."""
from second import *
import scipy.sparse as sp
from scipy.special import ndtr
from functools import lru_cache

FAM = [(a, b) for a in (0., .15, .3, .45, .6) for b in (0., .3, .6)]
NLAW = [1.15, 1.6, 2., 2.5, 3., 4., 5.5]
FMASS = [.3, .4, .5, .6, .7, .8, .9, 1.1]
VAR = [('halo', 1.)] + [(f, n) for f in FOOT for n in NLAW] + [('mass', q) for q in FMASS]
VB = [0, VAR.index(('canonical', 2.)), VAR.index(('alt', 2.)), VAR.index(('mass', .6))]     # worlds for which the box is redrawn
EAT = [0., .1, .2, .3, .4, .5, .6]          # share of the companions inside 150 kpc of red hosts that have been eaten
RIN = [100., 150., 200.]
NCNT = 9
NF = 1 + 2 * NB + NCNT
D2R = np.pi / 180
BASE = dict(margin=.15, ccut=0., cen=False, sat='own', mass='mh', floor='ring', tmpl=False)


# ------------------------------------------------------------------ missed neighbours: separation and crowding
TH = np.array([0., 10., 20., 30., 45., 60., 75., 90., 105., 120., 150., 200., 300., 600.])
CR = np.array([0, 1, 2, 3, 4, 5, 6, 8, 11, 1000])


def sky_xyz():
    s = load_sky()
    return np.stack([np.cos(s['dec'] * D2R) * np.cos(s['ra'] * D2R), np.cos(s['dec'] * D2R) * np.sin(s['ra'] * D2R), np.sin(s['dec'] * D2R)], 1)


def crowd_table():
    """share of targets with a redshift by separation (arcsec) and number of targets within 100 arcsec, round galaxies with a redshift;
    also that number for every galaxy that is a host in any table"""
    fn = os.path.join(CACHE, 'a4_crowd.npz')
    if not os.path.exists(fn):
        s = load_sky()
        ms = measured(s['flag'])
        xyz = sky_xyz()
        ta = cKDTree(xyz)
        n100 = np.zeros(len(ms), int)
        idx = np.where(ms)[0]
        n100[idx] = ta.query_ball_point(xyz[idx], 2 * np.sin(100. / 3600 * D2R / 2), return_length=True) - 1
        tm = cKDTree(xyz[ms])
        rng = np.random.default_rng(0)
        pick = rng.choice(idx, 400000, replace=False)
        cb = np.digitize(n100[pick], CR) - 1
        A = np.zeros((2, len(CR) - 1, len(TH) - 1))
        ch = 2 * np.sin(TH / 3600 * D2R / 2)
        for w, t in enumerate((ta, tm)):
            n = np.stack([t.query_ball_point(xyz[pick], c, return_length=True) if c > 0 else np.ones(len(pick)) for c in ch], 1)
            d = np.diff(n, axis=1)
            for k in range(len(CR) - 1):
                A[w, k] = d[cb == k].sum(0)
        np.savez(fn, A=A, n100=n100.astype(np.int16))
    f = np.load(fn)
    A = f['A']
    return (A[1] + 8.04) / (A[0] + 10), f['n100']


def a4_weights(t):
    c, n100 = crowd_table()
    th = t['R'] / (dang(t['z'][t['h']]) * 1000) / D2R * 3600
    return .804 / c[np.digitize(n100[t['gid'][t['h']]], CR) - 1, np.clip(np.digitize(th, TH) - 1, 0, len(TH) - 2)]


# ------------------------------------------------------------------ features: one row per host
def feats(n, h, R, dv, w):
    """columns: 1 | velocity bins at 30-300 kpc | velocity bins in the ring | counts inside 100, 150, 200, 500, ring, and the fast pairs inside the first four"""
    vb = np.digitize(np.abs(dv), EDGES) - 1
    ok = vb < NB
    r, c, v = [np.arange(n)], [np.zeros(n, int)], [np.ones(n)]
    for off, s in ((1, R < 300), (1 + NB, R > 700)):
        s = s & ok
        r.append(h[s]); c.append(off + vb[s]); v.append(w[s])
    fast = np.abs(dv) > 1000
    for k, s in enumerate([R < 100, R < 150, R < 200, R < 500, R > 700] + [fast & (R < x) for x in (100, 150, 200, 500)]):
        s = s & ok
        r.append(h[s]); c.append(np.full(s.sum(), 1 + 2 * NB + k)); v.append(w[s])
    return sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(n, NF))


@lru_cache(maxsize=2)
def sim_feats(si, margin, ccut, cen):
    T = [sim_table(si, l, margin) for l in range(3)]
    off = np.cumsum([0] + [len(t['m']) for t in T])
    t = {k: np.concatenate([x[k] + off[i] if k == 'h' else x[k] for i, x in enumerate(T)]) for k in T[0] if k != 'cut'}
    if cen:      # hosts that are satellites removed
        new = np.cumsum(t['cen']) - 1
        g = t['cen'][t['h']]
        pk = ('h', 'c', 'R', 'dv', 'r3', 'inhalo', 'msim', 'mst', 'cm')
        o = {k: t[k][g] for k in pk}
        o['h'] = new[o['h']]
        o.update({k: t[k][t['cen']] for k in t if k not in pk})
        t = o
    n = len(t['m'])
    g = t['cm'] > SAMPLES[si][3] + ccut
    h, R, dv = t['h'][g], t['R'][g], t['dv'][g]
    F0 = feats(n, h, R, dv, np.ones(len(h)))
    e = t['inhalo'][g] & (t['r3'][g] < 150)
    FE = feats(n, h[e], R[e], dv[e], np.ones(e.sum()))
    FE = FE - sp.csr_matrix((np.ones(n), (np.arange(n), np.zeros(n, int))), shape=(n, NF))      # no host column
    s = R < 300
    ih = t['inhalo'][g][s]
    ab = np.abs(dv[s])
    rr, cc = [], []
    for v, (kind, q) in enumerate(VAR):
        sc = np.ones(len(ab))
        if kind == 'mass':
            sc[ih] = np.sqrt(q)
        elif kind != 'halo':
            sc[ih] = np.sqrt(law_mass(q * 10 ** t['m'][h[s]] + t['mst'][g][s], t['r3'][g][s], kind) / t['msim'][g][s])[ih]
        b = np.digitize(ab * sc, EDGES) - 1
        k = b < NB
        rr.append(h[s][k]); cc.append(v * NB + b[k])
    rr, cc = np.concatenate(rr), np.concatenate(cc)
    FV = sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(n, len(VAR) * NB))
    return t, F0, FE, FV


# ------------------------------------------------------------------ who is blue
@lru_cache(maxsize=2)
def ranks(si, margin, cen, mass):
    t = sim_feats(si, margin, 0., cen)[0]
    rng = np.random.default_rng(99)
    b = np.clip(((t['m'] - 10.2) / .05).astype(int), 0, 60)
    M = t['mp'] if mass == 'mp' else np.where(t['cen'], t['mh'], t['mp'])
    hb = np.clip(((np.log10(M) - 10.5) / .1).astype(int), 0, 60)
    gm = gaussrank(M, b, rng)
    gc = gaussrank(t['con'], hb, rng)
    gg = gaussrank(load_sim()['rank1'][t['idx']], hb, rng)
    own = colour(t, blue_share(si, margin), 0, 0, own=True)
    return t, b, gm, gc, gg, own


def blue_flags(si, a, b_, m, draw, o):
    """label = - m*halo mass - a*concentration + b*recent growth + noise; the highest are blue, in the real share at each star mass"""
    t, b, gm, gc, gg, own = ranks(si, o['margin'], o['cen'], o['mass'])
    rng = np.random.default_rng(int(4000 + 100 * a * 10 + 10 * b_ * 10 + draw * 7919))
    noise = rng.standard_normal(900000)[t['idx']]
    lab = -m * gm - a * gc + b_ * gg + np.sqrt(max(0., 1 - a * a - b_ * b_ - m * m)) * noise
    share = blue_share(si, o['margin'])
    nb = np.bincount(b, minlength=61)
    fb = np.interp(10.225 + .05 * np.arange(61), *share)
    free = np.ones(len(b), bool) if o['sat'] == 'link' else t['cen']
    if o['sat'] == 'random':
        out = np.random.default_rng(5 + draw).random(len(b)) < fb[b]
    else:
        out = own.copy()
    want = fb * nb - np.bincount(b[~free], out[~free], minlength=61)
    fc = np.clip(want / np.maximum(np.bincount(b[free], minlength=61), 1), 0, 1)
    r = ndtr(gaussrank(-lab[free], b[free], rng))
    out[free] = r < fc[b[free]]
    return out


# ------------------------------------------------------------------ sums and the numbers
def sums(lab, W, F0, FE=None, FV=None, vs=None):
    """class sums for every row of host weights W: base (nw, 12, NF), eaten part of the red classes, velocity bins of the blue classes in other worlds"""
    nw = len(W)
    S, E = np.zeros((nw, NC, NF)), np.zeros((nw, NC, NF))
    V = np.zeros((nw, len(vs), 3, NB)) if FV is not None else None
    for k in range(NC):
        i = np.where(lab == k)[0]
        if not len(i):
            continue
        w = W[:, i].T
        S[:, k] = (F0[i].T @ w).T
        if FE is not None and k >= 3:
            E[:, k] = (FE[i].T @ w).T
        if FV is not None and k < 3:
            x = (FV[i].T @ w).T.reshape(nw, len(VAR), NB)
            V[:, :, k] = x[:, vs]
    return S, E, V


def fit_width_t(H, U, iters=60):
    """as fit_width, the floor having the given shape U instead of flat"""
    shp = H.shape[:-1]
    H = H.reshape(-1, NB)
    U = np.clip(U.reshape(-1, NB), 1e-6, None)
    U = U / U.sum(1, keepdims=True)
    N = H.sum(1)
    ed = EDGES

    def prob(s):
        s = s[:, None]
        z = erf(ed[None] / (np.sqrt(2) * s))
        nrm = z[:, -1:]
        g = np.diff(z, axis=1) / nrm
        d = -np.sqrt(2 / np.pi) * ed[None] / s * np.exp(-.5 * (ed[None] / s) ** 2)
        return g, np.diff(d, axis=1) / nrm - g * d[:, -1:] / nrm
    sg = np.exp(np.linspace(np.log(50), np.log(700), 28))
    best = np.full(len(H), -np.inf)
    f, ls = np.full(len(H), .2), np.full(len(H), np.log(150.))
    g0, _ = prob(sg)
    for ff in (.02, .1, .2, .35, .5, .7):
        for q, s in enumerate(sg):
            l = (H * np.log(np.clip((1 - ff) * g0[q] + ff * U, 1e-300, None))).sum(1)
            b = l > best
            best[b], f[b], ls[b] = l[b], ff, np.log(s)
    for it in range(iters):
        g, dg = prob(np.exp(ls))
        p = np.clip((1 - f)[:, None] * g + f[:, None] * U, 1e-300, None)
        ds, df, r = (1 - f)[:, None] * dg, U - g, H / p
        Ss, Sf = (r * ds).sum(1), (r * df).sum(1)
        Iss, Iff, Isf = N * (ds * ds / p).sum(1) + 1e-12, N * (df * df / p).sum(1) + 1e-12, N * (ds * df / p).sum(1)
        det = np.clip(Iss * Iff - Isf ** 2, 1e-30, None)
        dl, dF = (Iff * Ss - Isf * Sf) / det, (Iss * Sf - Isf * Ss) / det
        edge = (f <= 1e-9) & (Sf <= 0)
        dl, dF = np.where(edge, Ss / Iss, dl), np.where(edge, 0., dF)
        dl, dF = np.clip(dl, -.3, .3), np.clip(dF, -.2, .2)
        ls, f = np.clip(ls + dl, np.log(15), np.log(1500)), np.clip(f + dF, 0, .98)
        if np.all((np.abs(dl) < 1e-5) & (np.abs(dF) < 1e-5)):
            break
    return np.where(N > 0, np.exp(ls), np.nan).reshape(shp)


ARI = np.array([(x ** 2 - 900.) for x in RIN + [500.]]) / (1000. ** 2 - 700. ** 2)


def net(S, floor):
    """net counts inside 100, 150, 200, 500 kpc"""
    c = S[..., 1 + 2 * NB:]
    return c[..., :4] - (c[..., 4:5] * ARI if floor == 'ring' else 3 * c[..., 5:9])


def numbers(S, E, V, o, eat=(0.,)):
    """everything a world or a sky gives. Leading axis: redraws. Keys: lsb (nw, nv, 3) ln speed of blue classes; lkb ln company;
    co (nw, neat, 3) red curve; r (nw, neat, 3) ln company blue/red; pb (nw, 3 radii, 3) ln inner share; pr (nw, neat, 3, 3)"""
    fit = lambda H, U: fit_width_t(H, U) if o['tmpl'] else fit_width(H)[0]
    smooth = lambda U: (U * 1. + .02 * U.sum(-1, keepdims=True) * np.diff(EDGES) / 1500.)
    n = S[..., 0]
    Kb = net(S[:, :3], o['floor'])
    ub = smooth(S[:, :3, 1 + NB:1 + 2 * NB])
    if V is None:
        V = S[:, None, :3, 1:1 + NB]
    lsb = np.log(fit(V, np.broadcast_to(ub[:, None], V.shape)))
    lkb = np.log(np.maximum(Kb[..., 3] / np.maximum(n[:, :3], 1e-9), .003))
    pb = np.log(np.maximum(Kb[..., :3] / np.maximum(Kb[..., 3:], 1e-9), .02)).transpose(0, 2, 1)
    co, r, pr, sr, Krs = [], [], [], [], []
    for d in eat:
        T = S[:, 3:] - (d * E[:, 3:] if d else 0.)
        k = net(T, o['floor'])
        K = k[..., 3] / np.maximum(T[..., 0], 1e-9)
        H = T[..., 1:1 + NB]
        ls = np.log(fit(H, smooth(T[..., 1 + NB:1 + 2 * NB])))
        wt = H.sum(-1)
        use = (K > .02) & (wt > 0) & np.isfinite(ls)
        w = np.where(use, wt, 0.)
        lx, ly = np.log(np.where(use, K, 1.)), np.where(use, ls, 0.)
        X = np.stack([np.ones_like(lx), lx, lx ** 2], -1)
        co.append(np.linalg.solve(np.einsum('...i,...ij,...ik->...jk', w, X, X), np.einsum('...i,...ij,...i->...j', w, X, ly)[..., None])[..., 0])
        kr = np.stack([k[:, [c - 3 for c in g]].sum(1) for g in RED_IN_BLUE], 1)          # nw, 3, 4
        nr = np.stack([T[:, [c - 3 for c in g], 0].sum(1) for g in RED_IN_BLUE], 1)
        r.append(lkb - np.log(np.maximum(kr[..., 3] / nr, .003)))
        pr.append(np.log(np.maximum(kr[..., :3] / np.maximum(kr[..., 3:], 1e-9), .02)).transpose(0, 2, 1))
        sr.append(ls); Krs.append(K)
    st = lambda x: np.stack(x, 1)
    return dict(lsb=lsb, lkb=lkb, pb=pb, co=st(co), r=st(r), pr=st(pr), sr=st(sr), Kr=st(Krs))


def yof(q, v=0, d=0):
    """speed offsets: (nw, 3)"""
    c, x = q['co'][:, d], q['lkb']
    return q['lsb'][:, v] - (c[:, 0:1] + c[:, 1:2] * x + c[:, 2:3] * x * x)


# ------------------------------------------------------------------ jobs over the simulation
def famjob(arg):
    si, fams, o = arg
    t, F0, FE, FV = sim_feats(si, o['margin'], o['ccut'], o['cen'])
    nb = NBOOT_SIM if o.get('boots', True) else 0        # without redraws the noise of the box is taken from the main treatment
    W = np.ones((nb + 1, len(t['m'])))
    for b in range(1, nb + 1):
        W[b] = np.random.default_rng(9000 + b).poisson(1., 900000)[t['idx']]
    out = {}
    for f in fams:
        if f == 'own':
            specs = [ranks(si, o['margin'], o['cen'], o['mass'])[5]]
        else:
            specs = [blue_flags(si, f[0], f[1], m, d, o) for m in np.linspace(0, np.sqrt(1 - f[0] ** 2 - f[1] ** 2), 6) for d in range(NDRAW)]
        full, boot = [], []
        for bl in specs:
            lab = label(t['m'], bl)
            S, E, V = sums(lab, W, F0, FE, FV, list(range(len(VAR))))
            full.append(numbers(S[:1], E[:1], V[:1], o, EAT))
            if nb:
                boot.append(numbers(S[1:], E[1:], V[1:, VB], o))
        out[f] = ({k: np.stack([x[k][0] for x in full]) for k in full[0]}, {k: np.stack([x[k] for x in boot]) for k in boot[0]} if nb else None)
    return si, out


def worlds(fams=None, **kw):
    """all worlds of one treatment, cached: {(si, fam): (full, boot)}"""
    o = dict(BASE, **kw)
    fams = FAM + ['own'] if fams is None else fams
    key = 'a4w_' + '_'.join('%s%s' % (k, o[k]) for k in sorted(o)) + '.npy'
    fn = os.path.join(CACHE, key)
    if not os.path.exists(fn):
        jobs = [(si, fams[k::4], o) for si in range(3) for k in range(4)]
        R_ = {}
        with get_context('spawn').Pool(4) as p:
            for si, x in p.imap_unordered(famjob, jobs, chunksize=1):
                for f in x:
                    R_[(si, f)] = x[f]
        np.save(fn, np.array([R_], dtype=object), allow_pickle=True)
    R_ = np.load(fn, allow_pickle=True)[0]
    if not o.get('boots', True):
        B = worlds()
        R_ = {k: (R_[k][0], B[k][1]) for k in R_}
    return R_


class Lines:
    """quadratics of the 18 (or 27: speeds, blue shares, red shares) numbers against ln(company blue / red), for every family and every world,
    and the noise of the box at the sky's ratio r0"""

    def __init__(self, R_, r0, rin=1, d=0, absolute=False, fams=None, extra=0.):
        # extra: blue hosts hold (1 + extra) times the simulated company at the same halo mass, places unchanged
        le = np.log(1 + extra)
        self.fams = [f for f in (FAM + ['own'] if fams is None else fams) if (0, f) in R_]
        self.nq = 3 if absolute else 2
        self.co, self.cov, self.reach = {}, {}, {}
        for f in self.fams:
            C = np.zeros((len(VAR), 9 * self.nq, 3))
            B = np.zeros((NBOOT_SIM, len(VB), 9 * self.nq))
            lo, hi = np.empty(9), np.empty(9)
            for si in range(3):
                q, b = R_[(si, f)]
                for c in range(3):
                    x = q['r'][:, d, c] + le
                    k9 = 3 * si + c
                    lo[k9], hi[k9] = x.min(), x.max()
                    red = lambda co, lk: co[..., 0] + co[..., 1] * lk + co[..., 2] * lk * lk
                    y = q['lsb'][:, :, c] - red(q['co'][:, d], q['lkb'][:, c] + le)[:, None]
                    P_ = [q['pb'][:, rin, c], q['pr'][:, d, rin, c]] if absolute else [q['pb'][:, rin, c] - q['pr'][:, d, rin, c]]
                    C[:, k9] = self.fit(x, y).T
                    for i, z in enumerate(P_):
                        C[:, 9 * (i + 1) + k9] = self.fit(x, z[:, None]).T
                    x0 = np.array([1., r0[k9], r0[k9] ** 2])
                    for u in range(NBOOT_SIM):
                        xb = b['r'][:, u, 0, c] + le
                        yb = b['lsb'][:, u, :, c] - red(b['co'][:, u, 0], b['lkb'][:, u, c] + le)[:, None]
                        B[u, :, k9] = x0 @ self.fit(xb, yb)
                        P_ = [b['pb'][:, u, rin, c], b['pr'][:, u, 0, rin, c]] if absolute else [b['pb'][:, u, rin, c] - b['pr'][:, u, 0, rin, c]]
                        for i, z in enumerate(P_):
                            B[u, :, 9 * (i + 1) + k9] = x0 @ self.fit(xb, z[:, None])
            self.co[f] = C
            self.cov[f] = [np.cov(B[:, i].T) for i in range(len(VB))]
            self.reach[f] = (lo, hi)

    @staticmethod
    def fit(x, Y):
        if len(x) < 6:
            return np.stack([Y.mean(0), 0 * Y[0], 0 * Y[0]])
        return np.linalg.lstsq(np.stack([np.ones_like(x), x, x * x], 1), Y, rcond=None)[0]

    def line(self, f, r, v=0):
        rr = np.tile(r, self.nq)
        c = self.co[f][v]
        return c[:, 0] + c[:, 1] * rr + c[:, 2] * rr * rr

    def noise(self, f, v=0):
        return self.cov[f][0 if v == 0 else 1 if VAR[v][0] == 'canonical' else 2 if VAR[v][0] == 'alt' else 3]


def chi(x, L, C, k=None):
    k = np.arange(len(x)) if k is None else np.asarray(k)
    d = (x - L)[k]
    return float(d @ np.linalg.solve(C[np.ix_(k, k)], d))


def table(x, r, C, LN, k=None, fams=None, vs=None):
    """chi-square of every family (rows) and every world (columns)"""
    fams = [f for f in LN.fams if f != 'own'] if fams is None else fams
    vs = range(len(VAR)) if vs is None else vs
    return np.array([[chi(x, LN.line(f, r, v), C + LN.noise(f, v), k) for v in vs] for f in fams])


# ------------------------------------------------------------------ made-up skies
def mockjob(arg):
    """n skies of the real size from one world: hosts of every class drawn at the real numbers, link strength m nearest to the sky's company ratio"""
    si, f, v, n, target, nhost, o = arg
    t, F0, FE, FV = sim_feats(si, o['margin'], o['ccut'], o['cen'])
    ms = np.linspace(0, np.sqrt(1 - f[0] ** 2 - f[1] ** 2), 6)
    one = np.ones((1, len(t['m'])))
    best = min(ms, key=lambda m: np.abs(numbers(*sums(label(t['m'], blue_flags(si, f[0], f[1], m, 0, o)), one, F0, FE)[:2], None, o)['r'][0, 0] - target).mean())
    X, R3 = np.empty((n, 6)), np.empty((n, 3))
    for d in range(NDRAW):
        ids = np.arange(d, n, NDRAW)
        lab = label(t['m'], blue_flags(si, f[0], f[1], best, d, o))
        W = np.zeros((len(ids), len(lab)))
        for q, i in enumerate(ids):
            rng = np.random.default_rng(61000 + 10 * i + si)
            for c in range(NC):
                p = np.where(lab == c)[0]
                W[q] += np.bincount(rng.choice(p, int(nhost[c])), minlength=len(lab))
        S, E, V = sums(lab, W, F0, FE, FV, [v])
        z = numbers(S, E, V, o)
        X[ids] = np.concatenate([yof(z), z['pb'][:, 1] - z['pr'][:, 0, 1]], 1)
        R3[ids] = z['r'][:, 0]
    return si, X, R3, best


def mocks(f, v, n, r, pool, o=BASE):
    """(n, 18) numbers and (n, 9) ratios"""
    X, R9 = np.empty((n, 18)), np.empty((n, 9))
    for si, x, r3, m in pool.imap_unordered(mockjob, [(si, f, v, n, r[3 * si:3 * si + 3], real_hosts(si), o) for si in range(3)]):
        X[:, 3 * si:3 * si + 3], X[:, 9 + 3 * si:12 + 3 * si], R9[:, 3 * si:3 * si + 3] = x[:, :3], x[:, 3:], r3
    return X, R9


def real_hosts(si):
    t = sky_table(si)
    l = label(t['m'], ~t['q'])
    return np.bincount(l[l >= 0], minlength=NC)


# ------------------------------------------------------------------ the sky
def patches(t, n=64):
    g = np.zeros(len(t['m']), int)
    parts = [np.arange(len(g))]
    k = 0
    while len(parts) < n:
        new = []
        for p in parts:
            o = p[np.argsort(t['ra'][p] if k % 2 == 0 else t['dec'][p])]
            new += [o[:len(o) // 2], o[len(o) // 2:]]
        parts = new
        k += 1
    for i, p in enumerate(parts):
        g[p] = i
    return g


def sky18(weighted=True, margin=.15, ccut=0., pure=False, blue_shift=0., floor='ring', tmpl=False, rin=1, patch=False, nboot=NBOOT_SKY, redraw_seed=5):
    o = dict(floor=floor, tmpl=tmpl)
    Q_ = []
    for si in range(3):
        t = sky_table(si, margin)
        w = a4_weights(t) if weighted else np.ones(len(t['h']))
        g = t['cm'] > SAMPLES[si][3] + ccut
        F0 = feats(len(t['m']), t['h'][g], t['R'][g], t['dv'][g], w[g])
        lab = sky_labels(t, blue_shift, pure)
        N = len(lab)
        rng = np.random.default_rng(redraw_seed + si)
        W = np.ones((nboot + 1, N))
        pa = patches(t) if patch else None
        for b in range(1, nboot + 1):
            W[b] = np.bincount(rng.integers(0, 64, 64), minlength=64)[pa] if patch else np.bincount(rng.integers(0, N, N), minlength=N)
        S, _, _ = sums(lab, W, F0)
        Q_.append(numbers(S, S * 0, None, o))
    y = np.concatenate([yof(q) for q in Q_], 1)
    r = np.concatenate([q['r'][:, 0] for q in Q_], 1)
    pb, pr = (np.concatenate([q['pb'][:, rin] for q in Q_], 1), np.concatenate([q['pr'][:, 0, rin] for q in Q_], 1))
    x18, x27 = np.concatenate([y, pb - pr], 1), np.concatenate([y, pb, pr], 1)
    return dict(x=x18[0], cov=np.cov(x18[1:].T), xb=x18[1:], r=r[0], rb=r[1:], x27=x27[0], cov27=np.cov(x27[1:].T), q=Q_)
