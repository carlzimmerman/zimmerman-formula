"""Pair sums. arguments: sample (lenses, discs_own), survey (kids, decade), points (lens, rand), shapes (real, plant), chunk 0..3
Random points: 30 per lens, 2 to 5 Mpc away in projection (at most 1.5 deg), any direction, same z."""
import sys, time
from common import *
samp, surv, pts, shp, ch = sys.argv[1:6]
ch = int(ch)
NRAN = 30
d = np.load(os.path.join(B, samp+'.npz'))
q = np.flatnonzero(d['on_'+surv])
ra, dec, z = d['ra'][q], d['dec'][q], d['z'][q]
if pts == 'rand':
    rg = np.random.default_rng([20261223, samp == 'lenses', surv == 'kids'])
    n = len(q)
    r = np.sqrt(rg.uniform(2.**2, 5.**2, (NRAN, n)))*1e3/DA(z)
    big = np.minimum(1, np.radians(1.5)/(5e3/DA(z)))
    r = r*big
    t = rg.uniform(0, 2*np.pi, (NRAN, n))
    d0 = np.radians(dec)
    dr = np.arcsin(np.sin(d0)*np.cos(r)+np.cos(d0)*np.sin(r)*np.cos(t))
    da = np.arctan2(np.sin(t)*np.sin(r)*np.cos(d0), np.cos(r)-np.sin(d0)*np.sin(dr))
    ra = np.mod(ra+np.degrees(da), 360).ravel()
    dec = np.degrees(dr).ravel()
    z = np.tile(z, NRAN)
idx = np.arange(len(ra))
idx = idx[idx*4//len(idx) == ch]
ra, dec, z = (np.ascontiguousarray(a[idx]) for a in (ra, dec, z))
p = os.path.join(B, 'src_'+surv)
pos = np.load(p+'_pos.npy', mmap_mode='r')
e = np.load(p+'_e.npy', mmap_mode='r')
if shp == 'plant': g = np.load(p+'_plant_'+samp+'.npy', mmap_mode='r')
else: g = e
start = np.load(p+'_start.npy')
dmin, ny = np.load(p+'_grid.npy')
nb = 4 if surv == 'decade' else 1
n = len(ra)
W, T, X, V = (np.zeros((n, nb, NR)) for _ in range(4))
N = np.zeros((n, nb, NR), np.int64)
O = np.zeros((n, 8), np.int64)
P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
D = ctypes.c_double
t0 = time.time()
da, lc = DA(z), chi(z)
clib().measure(0 if surv == 'decade' else 1, n, P(ra), P(dec), P(z), P(da), P(lc), D(.2 if samp == 'lenses' else .15),
    P(EDGES), int(ny), D(dmin), P(start), P(pos[0]), P(pos[1]), P(g[0]), P(g[1]), P(e[2]), P(e[3]),
    P(CHIT), len(CHIT), D(DZ), D(C24PG), nb, P(W), P(T), P(X), P(V), P(N), P(O))
f = os.path.join(B, 'sum_%s_%s_%s_%s_%d.npz' % (samp, surv, pts, shp, ch))
np.savez(f, idx=idx, W=W.astype('f4'), T=T.astype('f4'), X=X.astype('f4'), V=V.astype('f4'), N=N.astype('i4'), O=O.astype('i4'))
print(samp, surv, pts, shp, ch, n, 'points', N.sum(), 'pairs', round(time.time()-t0, 1), 's')
