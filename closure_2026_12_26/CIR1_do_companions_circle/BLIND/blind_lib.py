import csv
import numpy as np
from scipy.spatial import cKDTree
C = 299792.458
O = 'closure_2026_12_26/CIR1_do_companions_circle/BLIND/'
X = '_external_data/'
_zz = np.linspace(0, .4, 8001)
_h = 1 / np.sqrt(.3089 * (1 + _zz)**3 + .6911)
_dc = np.r_[0, np.cumsum((_h[1:] + _h[:-1]) / 2 * np.diff(_zz))] * C / 67.74 * 1000


def DA(z):
    return np.interp(z, _zz, _dc) / (1 + z)     # kpc, physical


def vec(ra, de):
    r, d = np.radians(ra), np.radians(de)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def radec(u):
    return np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360, np.degrees(np.arcsin(np.clip(u[:, 2], -1, 1)))


def pos(uh, un):
    """separation (rad) and position angle (rad, north through east) of un seen from uh"""
    ra = np.arctan2(uh[:, 1], uh[:, 0])
    sd = uh[:, 2]
    cd = np.sqrt(1 - sd**2)
    a = -un[:, 0] * np.sin(ra) + un[:, 1] * np.cos(ra)
    b = -un[:, 0] * sd * np.cos(ra) - un[:, 1] * sd * np.sin(ra) + un[:, 2] * cd
    return np.arctan2(np.hypot(a, b), (un * uh).sum(1)), np.arctan2(a, b)


def flat(q, s):
    k = np.fromiter((len(a) for a in q), int, len(q))
    n = np.concatenate([np.asarray(a, int) for a in q]).astype(int)
    return np.repeat(np.arange(s, s + len(q)), k), n


def neigh(uh, zh, U, Z, rmax, vmax):
    """flat table of all neighbours: host, neighbour, R kpc, dv, position angle"""
    t = cKDTree(U)
    H, N = [], []
    th = np.minimum(rmax / DA(zh), 1.0)
    for s in range(0, len(uh), 20000):
        h, n = flat(t.query_ball_point(uh[s:s + 20000], 2 * np.sin(th[s:s + 20000] / 2)), s)
        g = np.abs(C * (Z[n] - zh[h]) / (1 + zh[h])) < vmax
        H.append(h[g])
        N.append(n[g])
    h, n = np.concatenate(H), np.concatenate(N)
    sep, pa = pos(uh[h], U[n])
    dv = C * (Z[n] - zh[h]) / (1 + zh[h])
    g = sep * 206265 > .01                      # not itself
    return h[g], n[g], (sep * DA(zh[h]))[g], dv[g], pa[g]


def ellipses():
    r = csv.reader(open(X + 'dtf1_desi_tf/sga.csv'))
    c = next(r)
    ii = [c.index(k) for k in ('ra', 'dec', 'pa', 'ba', 'd26')]
    a = np.array([[float(l[i] or 'nan') for i in ii] for l in r])
    a = a[np.isfinite(a).all(1) & (a[:, 4] > 0) & (a[:, 3] > 0)]
    return vec(a[:, 0], a[:, 1]), np.radians(a[:, 2]), a[:, 3], a[:, 4] * 30.   # half length in arcsec


def erad(uc, pa, ba, sma, un):
    s, p = pos(uc, un)
    s = s * 206265
    return np.hypot(s * np.cos(p - pa), s * np.sin(p - pa) / ba) / sma


def inside(U, E, f=1.):
    eu, pa, ba, a = E
    t = cKDTree(U)
    out = np.zeros(len(U), bool)
    for s in range(0, len(eu), 50000):
        e, n = flat(t.query_ball_point(eu[s:s + 50000], 2 * np.sin(f * a[s:s + 50000] / 206265 / 2) * 1.001), s)
        sep, _ = pos(eu[e], U[n])
        r = erad(eu[e], pa[e], ba[e], a[e], U[n])
        out[n[(r < f) & (sep * 206265 > 8)]] = True
    return out


def pairs(h):
    """all pairs inside each host; h must be sorted. returns row numbers i, j"""
    st = np.r_[0, np.flatnonzero(np.diff(h)) + 1]
    k = np.diff(np.r_[st, len(h)])
    I, J = [np.zeros(0, int)], [np.zeros(0, int)]
    for m in np.unique(k):
        if m < 2:
            continue
        a, b = np.triu_indices(m, 1)
        s = st[k == m]
        I.append((s[:, None] + a).ravel())
        J.append((s[:, None] + b).ravel())
    return np.concatenate(I), np.concatenate(J)


def angle(p1, p2):
    """0 = straight opposite, 180 = same direction"""
    return 180 - np.degrees(np.abs((p1 - p2 + np.pi) % (2 * np.pi) - np.pi))


def patch(u):
    ra, de = radec(u)
    return (ra // 15).astype(int) * 100 + np.floor((u[:, 2] + 1) / .15).astype(int)


def err(fn, hid, pid, vals, nb=1000, seed=1):
    """spread of fn(summed columns) over hosts drawn again, and over patches drawn again"""
    r = np.random.default_rng(seed)
    o = []
    for g in (hid, pid):
        _, g = np.unique(g, return_inverse=True)
        T = np.array([np.bincount(g, v) for v in vals])
        G = T.shape[1]
        s = [fn(T @ np.bincount(r.integers(0, G, G), minlength=G)) for b in range(nb)]
        o.append(np.nanstd(s))
    return o


def share(hit, hid, pid, sel):
    n = int(sel.sum())
    if n < 2:
        return np.nan, np.nan, n
    e = err(lambda t: t[0] / max(t[1], 1e-9), hid[sel], pid[sel], [hit[sel].astype(float), np.ones(n)])
    return hit[sel].mean(), max(e), n


def dee(hit, ang, hid, pid, sel):
    a = sel & (ang <= 15)
    b = sel & (ang >= 60) & (ang < 120)
    s = a | b

    def f(t):
        return t[0] / max(t[1], 1e-9) - t[2] / max(t[3], 1e-9)
    v = [(hit & a)[s].astype(float), a[s].astype(float), (hit & b)[s].astype(float), b[s].astype(float)]
    return f([x.sum() for x in v]), max(err(f, hid[s], pid[s], v)), int(a.sum()), int(b.sum())
