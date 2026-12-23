"""argument: checks (planted light, cross shear, random points) or reading (the light itself)"""
import sys
from common import *
from counts import load
from nz import beta
from scipy.cluster.vq import kmeans2
ALLC = (0, 1, 2, 3, 4)      # 0 KiDS, 1 to 4 DECADE bins
ZF, FF = [.05, .10, .15, .20, .25, .30], [1.0153, 1.0333, 1.0474, 1.0564, 1.0712, 1.0860]
def vec(ra, dec):
    a, b = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(b)*np.cos(a), np.cos(b)*np.sin(a), np.sin(b)], -1)
class Set:
    def __init__(s, samp, shp='real'):
        d = np.load(os.path.join(B, samp+'.npz'))
        s.samp, s.z = samp, d['z']
        s.lm = d['logmstar'] if samp == 'lenses' else d['logmstar_desi']
        s.cls = d['cls'] if samp == 'lenses' else np.zeros(len(s.z), int)
        s.d = {k: d[k] for k in d.files}
        s.v = vec(d['ra'], d['dec'])
        n = len(s.z)
        s.kids = d['on_kids']
        s.W = np.zeros((n, 5, NR)); s.T = s.W.copy(); s.X = s.W.copy(); s.V = s.W.copy()
        s.rT = s.W.copy(); s.rX = s.W.copy()      # mean light of random points, per class
        s.Bo = np.ones((n, 5, NR)); s.Bk = s.Bo.copy()
        for surv in ('kids', 'decade'):
            q = np.flatnonzero(d['on_'+surv]); z = s.z[q]; m = len(q)
            L, R = load(samp, surv, 'lens', shp), load(samp, surv, 'rand', shp)
            nr = len(R['W'])//m
            RR = {k: R[k].reshape((nr, m)+R[k].shape[1:]).astype(float) for k in 'WTXO'}
            if surv == 'kids':
                c = [0]; f1 = np.interp(z, ZF, FF)[:, None, None] if shp == 'real' else 1.; fT = f1; fW = 1.
            else:
                c = [1, 2, 3, 4]; h = np.where((d['ra'][q] > 95) & (d['ra'][q] < 285), 0, 1)
                b = np.where(h[:, None] == 0, beta(z, 0), beta(z, 1))
                iS = (DA(z)[:, None]*b/C24PG)[:, :, None]; fT = iS; fW = iS**2
            # light in Msun/pc^2: signal/1e6, weight x 1e12 -> keep T/1e6 with W, so T/W is Msun/pc^2
            ix = np.ix_(q, c)
            s.W[ix] = L['W']*fW; s.T[ix] = L['T']*fT/1e6; s.X[ix] = L['X']*fT/1e6; s.V[ix] = L['V']*fT**2/1e12
            ok = lambda o: (o.min(-1) > .5*o.mean(-1))*1.
            k = ok(RR['O']); nk = k.sum(0); okl = ok(L['O'])
            mean = {a: np.einsum('ri,rijk->ijk', k, RR[a])/np.maximum(nk, 1)[:, None, None] for a in 'WTX'}
            for g in np.unique(s.cls):
                i = s.cls[q] == g; use = i & (nk > 0)
                den = (mean['W']*fW)[use].sum(0)
                s.rT[np.ix_(q[i], c)] = ((mean['T']*fT)[use].sum(0)/den/1e6)[None]
                s.rX[np.ix_(q[i], c)] = ((mean['X']*fT)[use].sum(0)/den/1e6)[None]
                u2 = use & (okl > 0)
                bo = (L['W']*fW)[u2].sum(0)/(mean['W']*fW)[u2].sum(0)
                (s.Bo if surv == 'decade' else s.Bk)[np.ix_(q[i], c)] = bo[None]
        s.sel = np.ones(n, bool)
    def parts(s, m, u, comps=ALLC, rings=MAIN, sel=None, boost=True, rand=True, sig='T', kboost=False):
        """numerator and denominator per lens"""
        c = list(comps)
        W = s.W[:, c][:, :, rings]
        if sig == 'randT': S = s.rT[:, c][:, :, rings]*W
        elif sig == 'randX': S = s.rX[:, c][:, :, rings]*W
        else:
            S = (s.T if sig == 'T' else s.X)[:, c][:, :, rings]
            if rand: S = S-(s.rT if sig == 'T' else s.rX)[:, c][:, :, rings]*W
        if boost: S = S*s.Bo[:, c][:, :, rings]
        if kboost: S = S*s.Bk[:, c][:, :, rings]
        w = u[:, None, rings]
        a, b = (w*S).sum((1, 2)), (w*m[:, None, rings]*W).sum((1, 2))
        if sel is not None: a, b = a*sel, b*sel
        return a, b
def patches(v, seed=3, n=40, cen=None):
    if cen is None: cen, lab = kmeans2(v, n, minit='++', seed=seed, iter=50)
    return cen, np.argmax(v@cen.T/np.linalg.norm(cen, axis=1), 1)
RG = np.random.default_rng(77)
def jk(fun, labs, n=40):
    """labs: list of labels; fun(list of keep-weights) -> value"""
    x = np.array([fun([(l != p)*1. for l in labs]) for p in range(n)])
    return np.sqrt((n-1)/n*((x-x.mean(0))**2).sum(0))
def bs(fun, ns, n=400):
    x = np.array([fun([np.bincount(RG.integers(0, m, m), minlength=m).astype(float) for m in ns]) for _ in range(n)])
    return x.std(0)
def ratio(p, lab):
    a, b = p
    f = lambda w: (a*w[0]).sum()/(b*w[0]).sum()
    e1, e2 = jk(f, [lab]), bs(f, [len(a)])
    return f([1.]), max(e1, e2), e1, e2
def main():
    mode = sys.argv[1]
    np.set_printoptions(precision=3, suppress=True, linewidth=170)
    lab = {}
    cen = None
    for samp in ('lenses', 'discs_own'):
        s = Set(samp, 'plant' if mode == 'plant' else 'real')
        cen, lab[samp] = patches(s.v, cen=cen)
        a0 = A0['canonical']
        u = light(s.lm+.35, a0)
        if mode == 'plant':
            print(samp, 'planted light, asked 1')
            for nm, c in (('all', ALLC), ('KiDS', (0,)), ('DECADE', (1, 2, 3, 4)), ('near', (1, 2)), ('far', (3, 4))):
                print('  %-7s' % nm, *['%.3f +- %.3f' % ratio(s.parts(u, u, c, boost=False, rand=r), lab[samp])[:2] for r in (True, False)], '(second: random points not taken off)')
            print('  by ring', [round(ratio(s.parts(u, u, rings=slice(j, j+1), boost=False), lab[samp])[0], 3) for j in range(10)])
            continue
        m = at(forecast(a0), s.lm) if samp == 'lenses' else light(law_mass(s.d, a0), a0)
        print(samp, 'in units of the law light by spin (canonical), 45 to 300 kpc')
        for nm, c in (('all', ALLC), ('KiDS', (0,)), ('DECADE', (1, 2, 3, 4)), ('near', (1, 2)), ('far', (3, 4))):
            x = ratio(s.parts(m, u, c, sig='X'), lab[samp])
            print('  %-7s cross %.3f +- %.3f (patches %.3f, lenses %.3f); random points tangential %.3f, cross %.3f' % ((nm,)+x+(ratio(s.parts(m, u, c, sig='randT'), lab[samp])[0], ratio(s.parts(m, u, c, sig='randX'), lab[samp])[0])))
        x = np.array([ratio(s.parts(m, u, rings=slice(j, j+1), sig='X'), lab[samp])[:2] for j in range(10)])
        print('  cross by ring', x[:, 0], '+-', x[:, 1], 'chi2 %.1f of 10' % ((x[:, 0]/x[:, 1])**2).sum())
        x = np.array([ratio(s.parts(m, u, sel=s.cls == g, sig='X'), lab[samp])[:2] for g in np.unique(s.cls)])
        print('  cross by class', x[:, 0], '+-', x[:, 1])
        q = ~s.kids
        print('  DECADE repair factor by bin, mean over lenses, rings 20 to 1000'); print(s.Bo[q].mean(0)[1:])
        W = s.W
        print('  share of KiDS in the weight', (W[:, 0][:, MAIN]*u[:, MAIN]*m[:, MAIN]).sum()/(W[:, :, MAIN]*(u*m)[:, None, MAIN]).sum())
if __name__ == '__main__': main()
