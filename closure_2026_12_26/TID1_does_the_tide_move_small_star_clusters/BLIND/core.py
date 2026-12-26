"""Shared pieces: view, slope fit of one cluster, all clusters together, asked patterns, made-up skies."""
import os
for _v in ('VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[_v] = '1'
import numpy as np, pandas as pd, glob, pickle
from scipy.optimize import minimize
from nb import EXT, W, K, K2, G, TMYR, birth
KAP = 4.7405
R0 = 8.178
rad = np.radians


def basis(l, b):
    """radial, l and b unit vectors, X to the Galaxy's centre, Y to l=90, Z north; l,b in degrees"""
    l, b = rad(np.asarray(l, float)), rad(np.asarray(b, float))
    cl, sl, cb, sb, o = np.cos(l), np.sin(l), np.cos(b), np.sin(b), np.zeros_like(l)
    return np.stack([cb * cl, cb * sl, sb], -1), np.stack([-sl, cl, o], -1), np.stack([-sb * cl, -sb * sl, cb], -1)


def axes(l, b, Dkpc):
    """rows: x (away from the centre), y (turning), z (south) in X,Y,Z"""
    r, _, _ = basis(l, b)
    p = r * Dkpc - np.array([R0, 0, 0])
    x = np.array([p[0], p[1], 0.]) / np.hypot(p[0], p[1])
    y = np.array([x[1], -x[0], 0.])
    return np.array([x, y, np.cross(x, y)])


# equatorial to Galactic for proper motions
_ag, _dg, _ln = rad(192.859508), rad(27.128336), rad(122.932)


def pm_angle(ra, dec, b):
    ra, dec, b = rad(ra), rad(dec), rad(b)
    c1 = (np.sin(_dg) * np.cos(dec) - np.cos(_dg) * np.sin(dec) * np.cos(ra - _ag)) / np.cos(b)
    c2 = np.cos(_dg) * np.sin(ra - _ag) / np.cos(b)
    return c1, c2


def pm_to_lb(ra, dec, b, pa, pd_):
    c1, c2 = pm_angle(ra, dec, b)
    return c1 * pa + c2 * pd_, -c2 * pa + c1 * pd_


def err_to_lb(ra, dec, b, ea, ed, rho):
    c1, c2 = pm_angle(ra, dec, b)
    return np.sqrt((c1 * ea)**2 + (c2 * ed)**2 + 2 * c1 * c2 * rho * ea * ed), np.sqrt((c2 * ea)**2 + (c1 * ed)**2 - 2 * c1 * c2 * rho * ea * ed)


def tolocal(l, b, mul, mub, lc, bc, D, Vc):
    """stars on the sky -> places (pc) and speeds (km/s) in the flat frame of the cluster's middle, own motion Vc (X,Y,Z) taken out star by star"""
    r, el, eb = basis(l, b)
    rc, lc_, bc_ = basis(lc, bc)
    s = np.stack([r @ lc_, r @ bc_], -1) / (r @ rc)[:, None] * D
    dl, db = KAP * D / 1e3 * mul - el @ Vc, KAP * D / 1e3 * mub - eb @ Vc
    v3 = el * dl[:, None] + eb * db[:, None]
    return s, np.stack([v3 @ lc_, v3 @ bc_], -1)


def slope(s, v, e=None, c=4., it=15):
    """v = c + G s for both parts of the speed; one weight a star, bisquare in its two-way distance, nothing beyond c widths.
    returns slopes [ll, lb, bl, bb] (first letter: speed, second: place), sandwich covariance (4x4), km/s/kpc, and widths"""
    n = len(s)
    X = np.c_[np.ones(n), s]
    e2 = np.zeros((n, 2)) if e is None else e**2
    bt = np.zeros((3, 2))
    bt[0] = np.median(v, 0)
    w = np.ones(n)
    for k in range(it):
        r = v - X @ bt
        s2 = np.array([max((1.4826 * np.median(abs(r[:, j] - np.median(r[:, j]))))**2 - np.median(e2[:, j]), 1e-4) for j in (0, 1)])
        q = s2 + e2
        u = (r**2 / q).sum(1) / c**2
        w = np.where(u < 1, (1 - u)**2, 0)
        old = bt.copy()
        for j in (0, 1):
            Xw = X * (w / q[:, j])[:, None]
            bt[:, j] = np.linalg.lstsq(Xw.T @ X, Xw.T @ v[:, j], rcond=None)[0]
        if abs(bt - old).max() < 1e-5:
            break
    r = v - X @ bt
    I = []
    for j in (0, 1):
        Xw = X * (w / q[:, j])[:, None]
        H = np.linalg.pinv(Xw.T @ X)
        lev = np.minimum(np.einsum('ij,jk,ik->i', Xw, H, X), .9)
        I.append((Xw * (r[:, j] / (1 - lev))[:, None]) @ H)
    I = np.c_[I[0][:, 1:], I[1][:, 1:]] * 1e3
    return np.array([bt[1, 0], bt[2, 0], bt[1, 1], bt[2, 1]]) * 1e3, I.T @ I, np.sqrt(s2)


def together(y, C, Xs, robust=5., tau=None, own=True):
    """y (n,k) slopes, C (n,k,k), Xs (n,k,p). Scatter between clusters: tau2[0] in each slope, tau2[1] shared by the slopes of one cluster (its own growth). Returns coef, covariance, weights, tau2"""
    n, k = y.shape
    one = np.ones((k, k))
    w = np.ones(n)

    def solve(t2, w):
        Vi = np.linalg.inv(C + t2[0] * np.eye(k) + (t2[1] * one if k > 1 else 0))
        A = np.einsum('n,nkp,nkl,nlq->pq', w, Xs, Vi, Xs)
        c = np.linalg.solve(A, np.einsum('n,nkp,nkl,nl->p', w, Xs, Vi, y))
        r = y - Xs @ c
        m2 = np.einsum('nk,nkl,nl->n', r, Vi, r)
        return c, A, m2, Vi
    fixed = tau is not None
    t2 = np.array([9., 25.]) if tau is None else np.array(tau)
    for _ in range(6):
        if not fixed:
            def nll(p):
                q = np.exp(p)
                c, A, m2, Vi = solve(q, w)
                return .5 * (w * (m2 - np.linalg.slogdet(Vi)[1])).sum()
            t2 = np.exp(np.clip(minimize(nll, np.log(t2 + 1e-3), method='Nelder-Mead', options=dict(xatol=.05, fatol=.05, maxiter=80)).x, -8, 9))
        c, A, m2, _ = solve(t2, w)
        nw = np.where(m2 < (robust + k)**2, (1 - np.minimum(m2 / (robust + k)**2, 1))**2, 0)
        if abs(nw - w).max() < 1e-3:
            break
        w = nw
    return c, np.linalg.inv(A), w, t2


# ---------------------------------------------------------------- library
class Lib:
    """snapshots of made-up clusters, each brought to its present tidal radius"""

    def __init__(self, kind, vis=.4, first=2, sel=None):
        self.S = []
        t = []
        fc = '%s/cache_%s.pkl' % (EXT, kind)
        if vis == .4 and first == 2 and sel is None and os.path.exists(fc):
            self.S, self.t = pickle.load(open(fc, 'rb'))
            return
        for f in sorted(glob.glob('%s/%s_*.npz' % (EXT, kind))):
            z = np.load(f)
            m = z['m']
            sp = int(z['sp'])
            if sel is not None and not sel(z):
                continue
            seen = m >= np.quantile(m, 1 - vis)
            for k in range(first, len(z['x'])):
                x = z['x'][k].astype(float)
                cc = np.average(x, axis=0, weights=m * np.exp(-(x[:, :3]**2).sum(1) / 2))
                for h in (.6, .4, .3, .3, .3):
                    cc = np.average(x, axis=0, weights=m * np.exp(-((x[:, :3] - cc[:3])**2).sum(1) / 2 / h**2) + 1e-300)
                y = x - cc
                r = np.linalg.norm(y[:, :3], axis=1)
                o = np.argsort(r)
                Mc = np.cumsum(m[o])
                ok = np.where(Mc >= r[o]**3)[0]
                if len(ok) == 0:
                    continue
                Mb = Mc[ok[-1]]
                rj = Mb**(1 / 3)
                y = y[seen & (r < 3 * rj)]
                if Mb < .12 or len(y) < 40:
                    continue
                # speeds as seen without the turning of the frame
                y[:, 3] -= W * y[:, 1]
                y[:, 4] += W * y[:, 0]
                y /= rj                      # length by rj, speed by rj*sqrt(GM/rj^3)=rj
                h = []
                for a, b in ((0, 1), (0, 2), (1, 2)):
                    p = np.hypot(y[:, a], y[:, b])
                    h.append(np.median(p[p < 1]))
                y[:, 3:] -= np.median(y[np.linalg.norm(y[:, :3], axis=1) < .7, 3:], axis=0)
                self.S.append(y)
                t.append((np.mean(h), Mb * float(z['Ms']), (k + 1) * .75 * TMYR, sp, float(z['rh'])))
        self.t = np.array(t)
        if vis == .4 and first == 2 and sel is None:
            pickle.dump((self.S, self.t), open(fc, 'wb'))

    def weights(self, size, mass, age, w=(.12, .59, .47)):
        t = self.t
        lm = np.log(np.clip(mass, None, np.quantile(t[:, 1], .93)))
        la = np.log(np.clip(age, 60, 560))
        d = [np.log(t[:, 0] / np.clip(size, np.quantile(t[:, 0], .01), np.quantile(t[:, 0], .99))) / w[0], (np.log(t[:, 1]) - lm) / w[1], (np.log(t[:, 2]) - la) / w[2]]
        q = np.exp(-.5 * sum(x**2 for x in d)) + 1e-30
        return q / q.sum()


def own(c, vr=None):
    """the cluster's motion in X,Y,Z (km/s)"""
    r, el, eb = basis(c.l, c.b)
    ml, mb = pm_to_lb(c.ra, c.dec, c.b, c.pmra, c.pmdec)
    f = KAP * c.distance_50 / 1e3
    return r * (c.radial_velocity if vr is None else vr) + el * f * ml + eb * f * mb


def asked(cl, lib, K_=80, seed=1, fsize=1., fmass=1., deep=3.):
    """for each cluster: asked slopes with own motion zero (n,4) and with it minus those (n,4); mean over K_ made-up ones"""
    rng = np.random.default_rng(seed)
    A = np.zeros((len(cl), 4))
    H = np.zeros((len(cl), 4))
    for i, c in enumerate(cl.itertuples()):
        rJ = c.rJpc
        p = lib.weights(c.r50Jpc / rJ * fsize, c.MassJ * fmass, 10**(c.logAge50 - 6))
        R = axes(c.l, c.b, c.distance_50 / 1e3)
        rc, el, eb = basis(c.l, c.b)
        V = own(c)
        sv = np.sqrt(G * c.MassJ / rJ**3)
        T = np.array([el, eb, rc]) @ R.T
        for k in rng.choice(len(p), K_, p=p):
            y = lib.S[k]
            y = np.r_[y, y * [1, 1, -1, 1, 1, -1]]
            q = y[:, :3] @ T.T * rJ
            v = y[:, 3:] @ T.T * rJ * sv
            o = (np.hypot(q[:, 0], q[:, 1]) < rJ) & (abs(q[:, 2]) < deep * rJ)
            q, v = q[o], v[o]
            a = slope(q[:, :2], v[:, :2], it=8)[0]
            u = v[:, :2] - np.array([V @ el, V @ eb])[None] * (q[:, 2] / c.distance_50)[:, None]
            A[i] += a
            H[i] += slope(q[:, :2], u, it=8)[0] - a
    return A / K_, H / K_


# ---------------------------------------------------------------- made-up skies
def doubles(rng, n, frac):
    """extra speed on the sky (km/s) of the light of a hidden double: separations log-normal about 45 au, wide enough to pass as single"""
    a = 45 * 10**(1.4 * rng.normal(size=n))
    q = rng.random(n)
    v = 29.8 * np.sqrt(1.2 / a) * .5 * q * (1 - q**2.5)
    v = np.where((a > 12) & (rng.random(n) < frac), v, 0)
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    return d[:, :2] * v[:, None]


def sky(cl, st, kind, lib, seed, frac=.4, stray=0., posran=None):
    """whole made-up sky at the real places with the real star numbers and errors -> slopes and covariances"""
    rng = np.random.default_rng(seed)
    Y = np.zeros((len(cl), 4))
    C = np.zeros((len(cl), 4, 4))
    for i, c in enumerate(cl.itertuples()):
        el_, eb_ = st[c.id][2:4]
        n = len(el_)
        rJ, D = c.rJpc, c.distance_50
        sv = np.sqrt(G * c.MassJ / rJ**3)
        rc, el, eb = basis(c.l, c.b)
        if kind == 'round':
            y = birth(rng, 4 * n + 200, min(1.45 * c.r50Jpc / rJ, .8), 1., 0)[0]
        else:
            p = lib.weights(c.r50Jpc / rJ, c.MassJ, 10**(c.logAge50 - 6), w=(.1, .5, .47) if kind == 'tide' else (.12, .4, 9.))
            y = lib.S[rng.choice(len(p), p=p)]
            y = np.r_[y, y * [1, 1, -1, 1, 1, -1]]
            y = np.r_[y, -y]
        R = axes(c.l, c.b, D / 1e3)
        q = y[:, :3] @ R * rJ
        v = y[:, 3:] @ R * rJ * sv
        o = np.where(np.linalg.norm(q - np.outer(q @ rc, rc), axis=1) < rJ)[0]
        o = rng.choice(o, n, replace=len(o) < n)
        q, v = q[o], v[o]
        Vt = own(c, c.radial_velocity + min(c.radial_velocity_error if c.radial_velocity_error == c.radial_velocity_error else 3., 10.) * rng.normal())
        P = rc * D + q
        d = np.linalg.norm(P, axis=1)
        u = P / d[:, None]
        l, b = np.degrees(np.arctan2(u[:, 1], u[:, 0])), np.degrees(np.arcsin(u[:, 2]))
        _, e1, e2 = basis(l, b)
        U = v + Vt
        dv = doubles(rng, n, frac)
        ml = ((U * e1).sum(1) + dv[:, 0]) / (KAP * d / 1e3) + el_ * rng.normal(size=n)
        mb = ((U * e2).sum(1) + dv[:, 1]) / (KAP * d / 1e3) + eb_ * rng.normal(size=n)
        if stray > 0:
            z = rng.random(n) < stray
            m0 = [np.median(ml), np.median(mb)]
            w = 1.5 / (KAP * D / 1e3)
            ml = np.where(z, m0[0] + rng.uniform(-w, w, n), ml)
            mb = np.where(z, m0[1] + rng.uniform(-w, w, n), mb)
        s, vv = tolocal(l, b, ml, mb, c.l, c.b, D, own(c))
        Y[i], C[i], _ = slope(s, vv, np.c_[el_, eb_] * KAP * D / 1e3)
    return Y, C


def places():
    """clusters and star places and errors only"""
    cl = pd.read_pickle(EXT + '/cl.pkl')
    m = pd.read_pickle(EXT + '/st_places.pkl')
    el, eb = err_to_lb(m.ra.values, m.dec.values, m.b.values, m.pmra_error.values, m.pmdec_error.values, m.pmra_pmdec_corr.values)
    m['el'], m['eb'] = el, eb
    st = {i: (g.l.values, g.b.values, g.el.values, g.eb.values) for i, g in m.groupby('id')}
    return cl, st, m


def cosang(cl):
    """angle from x (away from the centre) toward y (turning) of the l direction; only the part in the plane"""
    f = []
    for c in cl.itertuples():
        R = axes(c.l, c.b, c.distance_50 / 1e3)
        el = basis(c.l, c.b)[1]
        f.append(np.arctan2(el @ R[1], el @ R[0]))
    return np.array(f)


def FH(Y, C, A, H, use=(0, 3), **k):
    """main reading: F, H, growth"""
    use = list(use)
    X = np.stack([A[:, use], H[:, use], np.ones((len(Y), len(use)))], -1)
    return together(Y[:, use], C[np.ix_(range(len(Y)), use, use)], X, **k)


def PQ(Y, C, H, f, **k):
    """l slopes alone = growth + h*H + P cos 2f + Q sin 2f -> [g, h, P, Q]"""
    X = np.stack([np.ones(len(f)), H[:, 0], np.cos(2 * f), np.sin(2 * f)], -1)[:, None]
    return together(Y[:, :1], C[:, :1, :1], X, **k)


ang = lambda P, Q: .5 * np.degrees(np.arctan2(Q, P))


def loadask(cl, tag):
    A, H = {}, {}
    for fn in glob.glob(EXT + '/ask_%s_[0-9].npz' % tag):
        z = np.load(fn)
        for i, a, h in zip(z['id'], z['A'], z['H']):
            A[i], H[i] = a, h
    nan = np.full(4, np.nan)
    return np.array([A.get(i, nan) for i in cl.id]), np.array([H.get(i, nan) for i in cl.id])


def boot(fun, n, B=300, seed=11):
    rng = np.random.default_rng(seed)
    return np.array([fun(rng.integers(0, n, n)) for _ in range(B)])
