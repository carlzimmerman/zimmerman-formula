"""Pair sums. arguments: survey (kids, decade), points (lens, rand), shapes (real, plant, plant200), chunk, number of chunks
Random points: 24 per lens, 2 to 5 Mpc away in projection (at most 1.5 deg), any direction, same z; summed per lens.
Kept twice: all random points, and only those with sources on all sides (octant test) for the source counts."""
import sys, time
from common import *
surv, pts, shp, ch, nch = sys.argv[1:6]
ch, nch = int(ch), int(nch)
NRAN = 24
d = np.load(os.path.join(WB, 'lenses.npz'))
q = np.flatnonzero(d['on_'+surv])
q = q[np.arange(len(q))*nch//len(q) == ch]
ra, dec, z = d['ra'][q], d['dec'][q], d['z'][q]
n = len(q)
if pts == 'rand':
    rg = np.random.default_rng([12, 23, 2, surv == 'kids', ch])
    r = np.sqrt(rg.uniform(4., 25., (n, NRAN)))*1e3/DA(z)[:, None]
    r *= np.minimum(1, np.radians(1.5)/(5e3/DA(z)))[:, None]
    t = rg.uniform(0, 2*np.pi, (n, NRAN))
    d0 = np.radians(dec)[:, None]
    dr = np.arcsin(np.sin(d0)*np.cos(r)+np.cos(d0)*np.sin(r)*np.cos(t))
    da = np.arctan2(np.sin(t)*np.sin(r)*np.cos(d0), np.cos(r)-np.sin(d0)*np.sin(dr))
    ra = np.mod(ra[:, None]+np.degrees(da), 360).ravel()
    dec = np.degrees(dr).ravel()
    z = np.repeat(z, NRAN)
ra, dec, z = (np.ascontiguousarray(a, float) for a in (ra, dec, z))
p = os.path.join(B, 'src_'+surv)
pos = np.load(p+'_pos.npy', mmap_mode='r')
e = np.load(p+'_e.npy', mmap_mode='r')
g = e if shp == 'real' else np.load(os.path.join(WB, 'src_%s_%s.npy' % (surv, shp)), mmap_mode='r')
start = np.load(p+'_start.npy')
dmin, ny = np.load(p+'_grid.npy')
nb = 4 if surv == 'decade' else 1
P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
D = ctypes.c_double
t0 = time.time()
def go(s):
    m = s.stop-s.start
    W, T, X, V = (np.zeros((m, nb, NR)) for _ in range(4))
    N = np.zeros((m, nb, NR), np.int64)
    O = np.zeros((m, 8), np.int64)
    a, b, c = ra[s], dec[s], z[s]
    da, lc = DA(c), chi(c)
    clib().measure(0 if surv == 'decade' else 1, m, P(a), P(b), P(c), P(da), P(lc), D(.2), P(EDGES), int(ny), D(dmin), P(start),
        P(pos[0]), P(pos[1]), P(g[0]), P(g[1]), P(e[2]), P(e[3]), P(CHIT), len(CHIT), D(DZ), D(C24PG), nb, P(W), P(T), P(X), P(V), P(N), P(O))
    return W, T, X, V, N, (O.min(-1) > .5*O.mean(-1))
f = os.path.join(WB, 'sum_%s_%s_%s_%d.npz' % (surv, pts, shp, ch))
if pts == 'lens':
    W, T, X, V, N, ok = go(slice(0, n))
    np.savez(f, q=q, W=W.astype('f4'), T=T.astype('f4'), X=X.astype('f4'), V=V.astype('f4'), N=N.astype('i4'), ok=ok)
else:
    A = {k: np.zeros((n, nb, NR), 'f4') for k in ('W', 'T', 'X', 'Wok', 'Nok')}
    nk = np.zeros(n, int)
    for i in range(0, n, 2000):
        j = min(n, i+2000)
        W, T, X, V, N, ok = go(slice(i*NRAN, j*NRAN))
        s = (j-i, NRAN, nb, NR)
        k = ok.reshape(j-i, NRAN)
        for a, b in (('W', W), ('T', T), ('X', X)): A[a][i:j] = b.reshape(s).sum(1)
        for a, b in (('Wok', W), ('Nok', N)): A[a][i:j] = (b.reshape(s)*k[:, :, None, None]).sum(1)
        nk[i:j] = k.sum(1)
    np.savez(f, q=q, nk=nk, **A)
print(surv, pts, shp, ch, n, 'lenses', round(time.time()-t0, 1), 's', flush=True)
