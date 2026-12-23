"""Sky, selection, matching, random points and stacking. Used by every check and by the final run."""
import ctypes
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import healpy as hp
from scipy.cluster.vq import kmeans2
from scipy.spatial import cKDTree
from common import STORE, EDGES, SHAPE, RESP, da, inv_sigcrit, offset, north, in_kids, unit

NTHREAD = 3
NDRAW = 80        # singles for each member
NRAND = 30        # random points for each pair (and 15 for each member of the sum)
NPATCH = 40
P = np.ctypeslib.ndpointer
F8, I8 = P(np.float64, flags='C'), P(np.int64, flags='C')
F4, I1 = P(np.float32, flags='C'), P(np.int8, flags='C')
lib = ctypes.CDLL(STORE + '/ring.so')
_geo = [ctypes.c_double, ctypes.c_double, ctypes.c_int64, I8, F8, F8, F8, I1]
lib.ringsum.argtypes = [ctypes.c_int64, F8, F8, F8, F8, F8, F8] + _geo + [F4, F4, F4, F8]
lib.plant.argtypes = [ctypes.c_int64, F8, F8, F8, F8, F8, ctypes.c_double, ctypes.c_double, F8, F8, ctypes.c_int] \
    + _geo + [F4, F4]
lib.ringsum.restype = lib.plant.restype = None
N_, W_, V_, T1, T2, X1, X2 = range(7)


def c8(x):
    return np.ascontiguousarray(x, dtype=np.float64)


class Shapes:
    """The sorted shape table."""

    def __init__(self, d=None):
        if d is None:
            d = {k: np.load('%s/s_%s.npy' % (STORE, k)) for k in ('ra', 'dec', 'g1', 'g2', 'w', 'bin')}
            dec = d.pop('dec')
            d['sd'], d['cd'] = np.sin(dec), np.cos(dec)
            with np.load(STORE + '/s_index.npz') as s:
                d.update(dec0=float(s['dec0']), band=float(s['band']), start=s['start'].astype(np.int64), s2=s['s2'])
        self.__dict__.update(d)

    def geo(self):
        return (self.band, self.dec0, len(self.start) - 1, self.start, self.ra, self.sd, self.cd, self.bin)

    def rotate(self, seed):
        """Turn every shape by a random angle. Any real signal is gone, the noise stays."""
        g = np.random.default_rng(seed)
        a = g.random(len(self.ra), dtype=np.float32) * np.float32(2 * np.pi)
        c, s = np.cos(a), np.sin(a)
        self.g1, self.g2 = self.g1 * c - self.g2 * s, self.g1 * s + self.g2 * c

    def rings(self, ra, dec, z, chunk=1000):
        """Ring sums, shape (n, 5, 7): n, W, V, T1, T2, X1, X2."""
        shp = np.shape(ra)
        ra, dec, z = (c8(np.ravel(x)) for x in (ra, dec, z))
        order = np.argsort(np.floor(dec * 5) * 1000 + ra, kind='stable')
        out = np.empty((len(ra), 5, 7))

        def job(k):
            i = order[k:k + chunk]
            o = np.empty((len(i), 5, 7))
            ed = c8(EDGES[None] / 1000 / da(z[i])[:, None])
            lib.ringsum(len(i), c8(np.radians(ra[i])), c8(np.radians(dec[i])), ed, c8(inv_sigcrit(z[i])),
                        c8(RESP[north(ra[i], dec[i])]), c8(self.s2), *self.geo(), self.w, self.g1, self.g2, o)
            out[i] = o
        with ThreadPoolExecutor(NTHREAD) as ex:
            list(ex.map(job, range(0, len(ra), chunk)))
        return out.reshape(shp + (5, 7))

    def plant(self, ra, dec, z, amp, sign, slope=0.8, soft=30., rmax=2500.):
        k2r = 1 / 1000 / da(z)
        lib.plant(len(ra), c8(np.radians(ra)), c8(np.radians(dec)), c8(rmax * k2r), c8(k2r), c8(amp), slope, soft,
                  c8(inv_sigcrit(z)), c8(RESP[north(ra, dec)]), sign, *self.geo(), self.g1, self.g2)


class Mask:
    """Covered by shapes, and not in the KiDS area."""

    def __init__(self):
        self.cov = np.load(STORE + '/cover1024.npy')

    def usable(self, ra, dec, z, need=0.75):
        ra, dec, z = np.asarray(ra), np.asarray(dec), np.asarray(z)
        ok = self.cov[hp.ang2pix(1024, ra, dec, nest=True, lonlat=True)] & ~in_kids(ra, dec)
        i = np.flatnonzero(ok)
        f = np.ones(len(i))
        for r in (350., 700., 1000.):
            for p in np.arange(8) * np.pi / 4:
                a, d = offset(ra[i], dec[i], np.degrees(r / 1000 / da(z[i])), np.full(len(i), p))
                f += self.cov[hp.ang2pix(1024, a, d, nest=True, lonlat=True)]
        ok[i[f / 25 < need]] = False
        return ok


def random_near(mask, ra, dec, z, rng, lo=0.4, hi=1.5):
    """For each lens one random point on the usable sky, 0.4 to 1.5 degrees away, with the lens redshift."""
    shp = np.shape(ra)
    ra, dec, z = (np.ravel(x) for x in (ra, dec, z))
    a, d = np.full(len(ra), np.nan), np.full(len(ra), np.nan)
    todo = np.arange(len(ra))
    for k in range(200):
        r = np.sqrt(rng.uniform(lo ** 2, hi ** 2, len(todo)))
        x, y = offset(ra[todo], dec[todo], r, rng.uniform(0, 2 * np.pi, len(todo)))
        ok = mask.usable(x, y, z[todo])
        a[todo[ok]], d[todo[ok]] = x[ok], y[ok]
        todo = todo[~ok]
        if len(todo) == 0:
            break
    # a lens on a small island of sky: any other usable place found for the same call
    if len(todo):
        good = np.flatnonzero(np.isfinite(a))
        j = rng.choice(good, len(todo))
        a[todo], d[todo] = a[j], d[j]
    return a.reshape(shp), d.reshape(shp)


class Sample:
    """Usable pairs, usable singles, the singles matched to each member, random points, patches."""

    def __init__(self, mask, seed=20261222, verbose=True, log=print):
        rng = np.random.default_rng(seed)
        with np.load(STORE + '/lenses.npz') as L:
            L = {k: L[k] for k in L.files}
        u = mask.usable(L['p_ra'], L['p_dec'], L['p_z'])
        s = mask.usable(L['s_ra'], L['s_dec'], L['s_z'])
        p = {k[2:]: L[k][u] for k in L if k[:2] == 'p_'}
        s = {k[2:]: L[k][s] for k in L if k[:2] == 's_'}
        n = len(p['ra'])
        log('usable pairs %d, usable singles %d' % (n, len(s['ra'])))
        idx = np.full((n, 2, NDRAW), -1)
        nm = np.zeros((n, 2), int)
        wide = np.zeros((n, 2), bool)
        oz = [np.flatnonzero(s['q'] == c) for c in (False, True)]
        oz = [o[np.argsort(s['z'][o])] for o in oz]
        for i in range(n):
            for k in (0, 1):
                o = oz[int(p['q'][i, k])]
                for dm, dz in ((0.05, 0.02), (0.1, 0.04)):
                    a, b = np.searchsorted(s['z'][o], [p['zm'][i, k] - dz, p['zm'][i, k] + dz])
                    c = o[a:b]
                    c = c[np.abs(s['m'][c] - p['m'][i, k]) < dm]
                    if len(c) >= 5:
                        break
                    wide[i, k] = True
                nm[i, k] = len(c)
                if len(c) >= 5:
                    idx[i, k] = np.concatenate([rng.permutation(c) for _ in range(-(-NDRAW // len(c)))])[:NDRAW]
        ok = (nm >= 5).all(1)
        log('singles that match a member: median %d, 5 per cent below %d; widened %d members; pairs dropped for want of '
            'singles %d' % (np.median(nm), np.percentile(nm, 5), wide[ok].sum(), (~ok).sum()))
        self.p = {k: v[ok] for k, v in p.items()}
        self.s, self.idx, self.nm = s, idx[ok], nm[ok]
        p, idx = self.p, self.idx
        self.n = n = ok.sum()
        # the point to stack round: half the pair's distance from the single, random direction
        sr, sd, self.dz = s['ra'][idx], s['dec'][idx], s['z'][idx]
        half = np.broadcast_to(p['rp'][:, None, None] / 2, idx.shape)
        ang = np.degrees(half.ravel() / 1000 / da(self.dz.ravel()))
        a, d = offset(sr.ravel(), sd.ravel(), ang, rng.uniform(0, 2 * np.pi, idx.size))
        self.dra, self.ddec = a.reshape(idx.shape), d.reshape(idx.shape)
        # random points: for the pairs, and for the singles of the sum
        t = (NRAND, 1)
        self.rz = np.tile(p['z'], t).T
        self.rra, self.rdec = random_near(mask, np.tile(p['ra'], t).T, np.tile(p['dec'], t).T, self.rz, rng)
        h = NRAND // 2
        self.qz = self.dz[:, :, :h]
        self.qra, self.qdec = random_near(mask, sr[:, :, :h], sd[:, :, :h], self.qz, rng)
        # patches of sky
        v = unit(p['ra'], p['dec'])
        k = min(NPATCH, max(4, n // 10))
        cen, _ = kmeans2(v, k, minit='++', seed=1, iter=50)
        tree = cKDTree(cen)
        near = lambda r, d: tree.query(unit(np.ravel(r), np.ravel(d)))[1].reshape(np.shape(r))
        self.npatch = k
        self.pp, self.dp = near(p['ra'], p['dec']), near(self.dra, self.ddec)
        self.rp_, self.qp = near(self.rra, self.rdec), near(self.qra, self.qdec)


def stack(tab, ran, sign, boost=True, comp=None):
    """tab, ran: summed tables (5, 7) divided by the number of points. Returns signal, cross, variance, boost.
    comp = 1 or 2 makes the signal from g1 or from g2 alone (each then counts twice)."""
    c1, c2 = {None: (1, sign), 1: (2, 0), 2: (0, 2 * sign)}[comp]
    W = tab[..., W_]
    B = W / ran[..., W_]
    b = B if boost else 1.
    t = b * (c1 * tab[..., T1] + c2 * tab[..., T2]) / W - (c1 * ran[..., T1] + c2 * ran[..., T2]) / ran[..., W_]
    x = b * (c1 * tab[..., X1] + c2 * tab[..., X2]) / W - (c1 * ran[..., X1] + c2 * ran[..., X2]) / ran[..., W_]
    return t, x, tab[..., V_] / W ** 2, B


class Result:
    """Everything that follows from the four tables: pairs, drawn singles, two random sets."""

    def __init__(self, S, tp, td, tr, tq, sign, boost=True, comp=None):
        self.S, self.sign, self.boost, self.comp = S, sign, boost, comp
        self.tp, self.td, self.tr, self.tq = tp, td, tr, tq
        self.a = dict(p=tp, d=td.mean(2), r=tr.mean(1), q=tq.mean(2))         # one row for each pair
        self.full = self.solve(self.a['p'].mean(0), self.a['d'].mean(0), self.a['r'].mean(0), self.a['q'].mean(0))
        self.varp = self.full['varp'] / S.n

    def solve(self, p, d, r, q, varp=None):
        P, Px, vp, Bp = stack(p, r, self.sign, self.boost, self.comp)
        D, Dx, _, Bd = stack(d, q, self.sign, self.boost, self.comp)       # shape (2, 5): first and second members
        w = SHAPE / (vp if varp is None else varp)
        f = lambda a, b: (w * a).sum() / (w * b).sum()
        return dict(Q=f(P, D.sum(0)), Q1=f(P, D[0]), Q2=f(P, D[1]), P=P, Px=Px, D=D, Dx=Dx, varp=vp, Bp=Bp, Bd=Bd,
                    Qx=f(Px, D.sum(0)), Ap=(w * P).sum() / (w * SHAPE).sum(), Ad=(w * D.sum(0)).sum() / (w * SHAPE).sum(),
                    Apx=(w * Px).sum() / (w * SHAPE).sum(), Adx=(w * Dx.sum(0)).sum() / (w * SHAPE).sum())

    def bootstrap(self, n=1000, seed=5):
        g = np.random.default_rng(seed)
        out = []
        for _ in range(n):
            c = g.multinomial(self.S.n, np.full(self.S.n, 1 / self.S.n)) / self.S.n
            out.append(self.solve(*(np.tensordot(c, self.a[k], 1) for k in 'pdrq')))
        return out

    def bootstrap2(self, n=200, seed=6):
        """As bootstrap, and every single galaxy also gets its own random weight (Poisson, mean one), the same
        wherever it is drawn. This counts the noise of singles that many members share."""
        g = np.random.default_rng(seed)
        S = self.S
        u, inv = np.unique(S.idx, return_inverse=True)
        inv = inv.reshape(S.idx.shape)
        flat = [self.td[:, k].reshape(-1, 35) for k in (0, 1)]
        out = []
        for _ in range(n):
            c = g.multinomial(S.n, np.full(S.n, 1 / S.n)) / S.n
            y = g.poisson(1., len(u)).astype(float)[inv]
            y *= (c[:, None] / np.maximum(y.mean(2), 1e-9))[..., None] / S.idx.shape[2]
            with np.errstate(all='ignore'):          # the vendor's matrix product raises false flags
                d = np.stack([(y[:, k].ravel() @ flat[k]).reshape(5, 7) for k in (0, 1)])
            assert np.isfinite(d).all()
            out.append(self.solve(np.tensordot(c, self.a['p'], 1), d, np.tensordot(c, self.a['r'], 1),
                                  np.tensordot(c, self.a['q'], 1)))
        return out

    def half(self, take):
        """Same pairs, but the sum made only from singles for which take is true."""
        c = take[self.S.idx].astype(float)
        nn = c.sum(2)
        c /= np.maximum(nn, 1)[..., None]
        d = np.einsum('ijk,ijkab->jab', c, self.td, optimize=True) / (nn > 0).sum(0)[:, None, None]
        return self.solve(self.a['p'].mean(0), d, self.a['r'].mean(0), self.a['q'].mean(0))

    def jackknife(self):
        S, out = self.S, []
        for k in range(S.npatch):
            m = [(x != k) for x in (S.pp, S.dp, S.rp_, S.qp)]
            p = self.tp[m[0]].mean(0)
            r = self.tr[m[0]]
            r = (r * m[2][m[0]][..., None, None]).sum((0, 1)) / m[2][m[0]].sum()
            both = []
            for t, mm in ((self.td, m[1]), (self.tq, m[3])):
                # each kept pair keeps weight one: mean over its singles outside the patch
                c = mm[m[0]].astype(float)
                nn = c.sum(2)
                c /= np.maximum(nn, 1)[..., None]
                x = np.einsum('ijk,ijkab->jab', c, t[m[0]], optimize=True)
                both.append(x / (nn > 0).sum(0)[:, None, None])
            out.append(self.solve(p, both[0], r, both[1]))
        return out


def boot_err(o, k):
    return np.std([x[k] for x in o], axis=0, ddof=1)


def jack_err(o, k):
    x = np.array([y[k] for y in o])
    return np.sqrt((len(x) - 1) / len(x) * ((x - x.mean(0)) ** 2).sum(0))
