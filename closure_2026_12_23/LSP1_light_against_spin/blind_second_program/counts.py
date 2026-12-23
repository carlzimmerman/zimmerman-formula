"""Source counts round lenses and random points; no tangential shear is printed."""
from common import *
def load(samp, surv, pts, shp='real'):
    f = [np.load(os.path.join(B, 'sum_%s_%s_%s_%s_%d.npz' % (samp, surv, pts, shp, c))) for c in range(4)]
    return {k: np.concatenate([a[k] for a in f]) for k in f[0].files}
if __name__ == '__main__':
    np.set_printoptions(precision=3, suppress=True, linewidth=160)
    for samp in ('lenses', 'discs_own'):
        d = np.load(os.path.join(B, samp+'.npz'))
        for surv in ('kids', 'decade'):
            q = d['on_'+surv]
            z = d['z'][q]
            n = q.sum()
            L = load(samp, surv, 'lens')
            R = load(samp, surv, 'rand')
            oL, oR = L['O'], R['O'].reshape(-1, n, 8)
            def ok(o): return (o.min(-1) > .5*o.mean(-1))
            print(samp, surv, 'octant test passed by lenses %.3f, random %.3f' % (ok(oL).mean(), ok(oR).mean()), 'none at all: %.3f %.3f' % ((oL.sum(1) == 0).mean(), (oR.sum(2) == 0).mean()))
            k = ok(oR)*1.
            nk = k.sum(0)
            use = (nk > 0) & ok(oL)
            for nm, sel in (('all', use), ('z<.1', use & (z < .1)), ('z>.1', use & (z >= .1))):
                nr = np.einsum('ri,rijk->ijk', k, R['N'].reshape(-1, n, *L['N'].shape[1:]))/np.maximum(nk, 1)[:, None, None]
                print(nm, sel.sum()); print(L['N'][sel].sum(0)/nr[sel].sum(0))
