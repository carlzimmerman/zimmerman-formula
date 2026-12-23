"""Everything as sums per patch of sky (80), group x class (24 cells), source part (0 KiDS, 1 to 4 DECADE bins) and ring (10),
so leaving a patch out redoes the random points, the repair for sources at the lens, b and the ratios together."""
import glob
from common import *
from nz import beta
from scipy.cluster.vq import kmeans2
NP = 80
ZF, FF = [.05, .10, .15, .20, .25, .30], [1.0153, 1.0333, 1.0474, 1.0564, 1.0712, 1.0860]
NEAR, FAR = slice(2, 7), slice(7, 10)
_l = np.load(os.path.join(WB, 'lenses.npz'))
d = {k: _l[k] for k in _l.files}
n = len(d['z'])
lm, z, grp = d['logmstar'], d['z'], d['group']
cell = grp*6+d['cls']
_a, _b = np.radians(d['ra']), np.radians(d['dec'])
vec = np.stack([np.cos(_b)*np.cos(_a), np.cos(_b)*np.sin(_a), np.sin(_b)], -1)
_f = os.path.join(WB, 'patch.npy')
if not os.path.exists(_f):
    cen, _ = kmeans2(vec[grp == 0], NP, minit='++', seed=11, iter=60)
    np.save(_f, np.argmax(vec@cen.T/np.linalg.norm(cen, axis=1), 1))
patch = np.load(_f)
key = patch*24+cell
def load(surv, pts, shp):
    f = sorted(glob.glob(os.path.join(WB, 'sum_%s_%s_%s_*.npz' % (surv, pts, shp))), key=lambda s: int(s[:-4].split('_')[-1]))
    f = [np.load(x) for x in f]
    return {k: np.concatenate([a[k] for a in f]) for k in f[0].files}
class Data:
    """arrays [lens, 5, 10] in Msun/pc^2 units: T/W is a signal"""
    def __init__(s, shp='real'):
        z5 = lambda: np.zeros((n, 5, NR), 'f4')
        s.W, s.T, s.X, s.V, s.RW, s.RT, s.RX, s.CL, s.CR = (z5() for _ in range(9))
        s.lok = np.zeros(n, bool)
        for surv, c in (('kids', slice(0, 1)), ('decade', slice(1, 5))):
            L, R = load(surv, 'lens', shp), load(surv, 'rand', 'real')
            q = L['q']
            assert (R['q'] == q).all() and len(q) == d['on_'+surv].sum()
            zz = z[q]
            if surv == 'kids':
                fT = np.interp(zz, ZF, FF)[:, None, None] if shp == 'real' else 1.
                fW = 1.
            else:
                nor = (d['ra'][q] > 95) & (d['ra'][q] < 285)
                b = np.where(nor[:, None], beta(zz, 0), beta(zz, 1))
                fT = (DA(zz)[:, None]*b/C24PG)[:, :, None]
                fW = fT**2
            s.W[q, c] = L['W']*fW
            s.T[q, c] = L['T']*fT/1e6
            s.X[q, c] = L['X']*fT/1e6
            s.V[q, c] = L['V']*fT**2/1e12
            s.RW[q, c] = R['W']*fW/24
            s.RT[q, c] = R['T']*fT/1e6/24
            s.RX[q, c] = R['X']*fT/1e6/24
            k = L['ok'] & (R['nk'] > 5)
            s.lok[q] = k
            s.CL[q, c] = L['W']*fW*k[:, None, None]
            s.CR[q, c] = R['Wok']*fW*(k/np.maximum(R['nk'], 1))[:, None, None]
def S(A, sel):
    """sum of [lens, 5 or 1, 10] over patch and cell"""
    A = A[sel]
    out = np.zeros((NP*24,)+A.shape[1:])
    k = key[sel]
    o = np.argsort(k, kind='stable')
    k = k[o]
    st = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
    out[k[st]] = np.add.reduceat(A[o].astype(float), st, 0)
    return out.reshape((NP, 24)+A.shape[1:])
def loo(x): return np.concatenate([x.sum(0)[None], x.sum(0)[None]-x])      # [0] = all sky, then each patch left out
def div(a, b): return np.where(b > 0, a/np.where(b > 0, b, 1), 0.)
def jk(x):
    """x [81, ...]: value, covariance or error"""
    y = x[1:]-x[1:].mean(0)
    return (NP-1)/NP*np.tensordot(y, y, (0, 0)) if x.ndim == 2 else np.sqrt((NP-1)/NP*(y**2).sum(0))
def boost(D, sel):
    """repair: sources round lenses over round random points; per group, source part and ring, all classes of a group together"""
    a, b = loo(S(D.CL, sel)), loo(S(D.CR, sel))
    a, b = (x.reshape(NP+1, 4, 6, 5, NR).sum(2) for x in (a, b))
    r = np.where(b > 0, a/np.where(b > 0, b, 1), 1.)
    return r
def Bfac(D, sel, rep='std'):
    """std (settled after the counts, before the reading): DECADE as counted, since lone lenses truly miss sources at their own
    redshift (bin 1, 0.96 at 200 kpc, bins 3 and 4 at 1.00); KiDS never below 1, since its loss at 20 to 45 kpc is the lens hiding sources.
    floor: nowhere below 1"""
    r = boost(D, sel)
    if rep == 'floor': r = np.maximum(1, r)
    else: r[:, :, 0] = np.maximum(1, r[:, :, 0])
    return np.repeat(r, 6, axis=1)
class Row:
    """num [81, 5, 10], minus b part, denominators for any model"""
    def __init__(s, D, sel, u, sig='T', rand=True, rep='std', a=None):
        uu = u[:, None, :]
        s.D, s.sel, s.uW = D, sel, uu*D.W
        Bo = 1. if rep == 'none' else Bfac(D, sel, rep)
        s.Bo = Bo
        if sig in ('T', 'X'): N = loo(S(uu*getattr(D, sig), sel))
        else: N = 0.
        if rand or sig in ('randT', 'randX'):
            r = div(loo(S(D.RT if sig in ('T', 'randT') else D.RX, sel)), loo(S(D.RW, sel)))
            N = (N-r*loo(S(s.uW, sel))) if sig in ('T', 'X') else r*loo(S(s.uW, sel))
        s.N = (Bo*N).sum(1)
        s.A = (Bo*loo(S(s.uW*(d['around'] if a is None else a)[:, None, :], sel))).sum(1)
    def den(s, m): return loo(S(s.uW*m[:, None, :], s.sel)).sum(1)
def fitb(D, sel, sig='T', rings=slice(3, 10), comps=slice(0, 5), rep='std', own=None):
    """b [81] from differences in 'around' inside a cell (group, class, source part, ring)"""
    a = d['around'][:, None, :]
    Y = getattr(D, sig) if own is None else D.W*own[:, None, :]
    Bo = 1. if rep == 'none' or own is not None else Bfac(D, sel, rep)
    W, aW, aaW, T, aT = (loo(S(x, sel)) for x in (D.W, a*D.W, a*a*D.W, Y, a*Y))
    num = Bo*(aT-div(aW*T, W))
    den = aaW-div(aW**2, W)
    return num[:, :, comps, rings].sum((1, 2, 3))/den[:, :, comps, rings].sum((1, 2, 3))
def ratio(N, M, comps, rings): return N[:, comps][:, :, rings].sum((1, 2))/M[:, comps][:, :, rings].sum((1, 2))
