"""Empty places through the lenses' own rule for alone. argument: check (do the lenses keep the rule?) or survey, chunk, chunks.
24 places per lone lens, 2 to 5 Mpc away (at most 1.5 deg), on sky with shear sources in the same 0.1 deg cell and at least 10 DESI targets within 0.25 deg;
no regard to galaxies there. Summed per lens four ways: 0 all, 1 part 1 kept, 2 part 2 kept, 3 both."""
import sys, time
from common import *
so = os.path.join(WB, 'rule.so')
if not os.path.exists(so): subprocess.check_call(['cc', '-O3', '-shared', '-fPIC', '-o', so, os.path.join(HERE, 'rule.c')])
R_ = ctypes.CDLL(so)
P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
D = ctypes.c_double
class Cat:
    def __init__(s, f, key=None, sign=1., z=False):
        c = np.load(os.path.join(WB, f))
        ra, dec = np.mod(c['ra'].astype(float), 360), c['dec'].astype(float)
        s.dmin = np.floor(dec.min())-1
        s.ny = int(np.ceil((dec.max()+1-s.dmin)/.1))
        k = np.floor((dec-s.dmin)/.1).astype(np.int64)*3600+np.minimum((ra/.1).astype(np.int64), 3599)
        o = np.argsort(k, kind='stable')
        s.st = np.r_[0, np.cumsum(np.bincount(k, minlength=s.ny*3600))].astype(np.int64)
        s.ra, s.dec = ra[o].copy(), dec[o].copy()
        s.key = sign*c[key][o].astype(float) if key else np.zeros(len(ra))
        s.z = c['z'][o].astype(float) if z else np.zeros(len(ra))
    def count(s, ra, dec, rad, thr=None, zl=None, dz=None):
        n = len(ra)
        a = [np.ascontiguousarray(np.broadcast_to(x, n), float) for x in (ra, dec, rad, -1. if thr is None else thr, 0. if zl is None else zl, 1. if dz is None else dz)]
        out = np.zeros(n, np.int32)
        R_.count(ctypes.c_long(n), *[P(x) for x in a], ctypes.c_long(s.ny), D(s.dmin), P(s.st), P(s.ra), P(s.dec), P(s.key), P(s.z), P(out))
        return out
UNK, MEA, ALL_ = Cat('desi_unknown_redshift.npz', 'app_mag', -1.), Cat('desi_measured.npz', 'logmstar', 1., True), Cat('desi_all_targets.npz')
def part1(ra, dec, z, lm): return MEA.count(ra, dec, np.degrees(500/DA(z)), lm+.3, z, 1500/CL*(1+z)) == 0
def part2(ra, dec, z, mag): return UNK.count(ra, dec, np.degrees(300/DA(z)), -mag) == 0
d = np.load(os.path.join(WB, 'lenses.npz'))
if sys.argv[1] == 'check':
    a = [d[k] for k in ('ra', 'dec', 'z')]
    p1, p2 = part1(*a, d['logmstar']), part2(*a, d['app_mag'])
    n = ALL_.count(a[0], a[1], .25)
    print('DESI targets within 0.25 deg of a lens: 1, 50 per cent', np.percentile(n, [1, 50]))
    for g in range(4):
        q = d['group'] == g
        print('group', g, 'keep part 1 %.4f, part 2 %.4f, both %.4f' % (p1[q].mean(), p2[q].mean(), (p1&p2)[q].mean()))
    sys.exit()
surv, ch, nch = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
NR_, NC = 24, 80
q = np.flatnonzero(d['on_'+surv] & (d['group'] < 2))
q = q[np.arange(len(q))*nch//len(q) == ch]
n = len(q)
p = os.path.join(B, 'src_'+surv)
pos, e = np.load(p+'_pos.npy', mmap_mode='r'), np.load(p+'_e.npy', mmap_mode='r')
start = np.load(p+'_start.npy')
dmin, ny = np.load(p+'_grid.npy')
nb = 4 if surv == 'decade' else 1
rg = np.random.default_rng([77, surv == 'kids', ch])
A = {k: np.zeros((n, 4, nb, NR), 'f4') for k in ('W', 'T', 'X', 'Wok')}
npl, nok = np.zeros((n, 4), int), np.zeros((n, 4), int)
t0 = time.time()
for i in range(0, n, 2000):
    l = q[i:i+2000]
    m = len(l)
    z0 = d['z'][l]
    r = np.sqrt(rg.uniform(4., 25., (m, NC)))*(np.minimum(1e3/DA(z0), np.radians(1.5)/5))[:, None]
    t = rg.uniform(0, 2*np.pi, (m, NC))
    d0 = np.radians(d['dec'][l])[:, None]
    dr = np.arcsin(np.sin(d0)*np.cos(r)+np.cos(d0)*np.sin(r)*np.cos(t))
    ra = np.mod(d['ra'][l][:, None]+np.degrees(np.arctan2(np.sin(t)*np.sin(r)*np.cos(d0), np.cos(r)-np.sin(d0)*np.sin(dr))), 360).ravel()
    dec = np.degrees(dr).ravel()
    y = np.floor((dec-dmin)/.1).astype(int)
    c = np.clip(y, 0, int(ny)-1)*3600+np.minimum((ra/.1).astype(int), 3599)
    good = (y >= 0) & (y < ny) & (start[c+1] > start[c])
    good[good] = ALL_.count(ra[good], dec[good], .25) >= 10
    G_ = good.reshape(m, NC)
    k = np.flatnonzero((G_ & (np.cumsum(G_, 1) <= NR_)).ravel())
    own = k//NC
    ra, dec, z, lm, mag = np.ascontiguousarray(ra[k]), np.ascontiguousarray(dec[k]), z0[own].copy(), d['logmstar'][l][own], d['app_mag'][l][own]
    f1, f2 = part1(ra, dec, z, lm), part2(ra, dec, z, mag)
    K = len(k)
    W, T, X, V = (np.zeros((K, nb, NR)) for _ in range(4))
    N, O = np.zeros((K, nb, NR), np.int64), np.zeros((K, 8), np.int64)
    da, lc = DA(z), chi(z)
    clib().measure(0 if surv == 'decade' else 1, K, P(ra), P(dec), P(z), P(da), P(lc), D(.2), P(EDGES), int(ny), D(dmin), P(start), P(pos[0]), P(pos[1]),
        P(e[0]), P(e[1]), P(e[2]), P(e[3]), P(CHIT), len(CHIT), D(DZ), D(C24PG), nb, P(W), P(T), P(X), P(V), P(N), P(O))
    ok = O.min(-1) > .5*O.mean(-1)
    for j, f in enumerate((np.ones(K, bool), f1, f2, f1 & f2)):
        npl[i:i+m, j] = np.bincount(own[f], minlength=m)
        nok[i:i+m, j] = np.bincount(own[f & ok], minlength=m)
        for nm, Y, w in (('W', W, f), ('T', T, f), ('X', X, f), ('Wok', W, f & ok)):
            s = np.zeros((m, nb, NR))
            np.add.at(s, own[w], Y[w])
            A[nm][i:i+m, j] = s
np.savez(os.path.join(WB, 'places_%s_%d.npz' % (surv, ch)), q=q, npl=npl, nok=nok, **A)
s = npl.sum(0)
print(surv, ch, n, 'lenses; places %d, share keeping part 1 %.3f, part 2 %.3f, both %.3f; lenses with fewer than 24 places %.4f, none %.4f; %d s' % (s[0], s[1]/s[0], s[2]/s[0], s[3]/s[0], (npl[:, 0] < 24).mean(), (npl[:, 0] == 0).mean(), time.time()-t0), flush=True)
