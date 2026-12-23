"""Put the raw shapes in cells of 0.1 deg. argument: kids or decade. Writes _external_data/lsp1_blind/src_*"""
import sys
from common import *
CELL = 0.1
NX = 3600
def store(name, ra, dec, e1, e2, w, aux):
    ra = np.mod(ra, 360.)
    dmin = np.floor(dec.min())-1
    ny = int(np.ceil((dec.max()+1-dmin)/CELL))
    c = np.floor((dec-dmin)/CELL).astype(np.int64)*NX+np.minimum(np.floor(ra/CELL).astype(np.int64), NX-1)
    o = np.argsort(c, kind='stable')
    st = np.r_[0, np.cumsum(np.bincount(c, minlength=ny*NX))].astype(np.int64)
    p = os.path.join(B, 'src_'+name)
    np.save(p+'_pos.npy', np.stack([ra[o], dec[o]]))
    np.save(p+'_e.npy', np.stack([e1[o], e2[o], w[o], aux[o]]).astype(np.float32))
    np.save(p+'_start.npy', st)
    np.save(p+'_grid.npy', np.array([dmin, ny]))
    print(name, len(ra), 'sources; mean e1 e2 (weighted)', np.average(e1, weights=w), np.average(e2, weights=w), 'rms', np.sqrt(np.average(e1**2, weights=w)), 'mean weight', w.mean())
if sys.argv[1] == 'kids':
    m = np.load(EXT+'/fsk1/legacy_north.npy', mmap_mode='r')
    a = np.array(m[:6])
    a = a[:, a[4] > 0]
    store('kids', *a)
else:
    sg = float(open(EXT+'/wfi21/store/sign.txt').read())
    L = [x.strip() for x in open(EXT+'/wfi21/store/blocks.txt') if x.strip()]
    P = []
    for f in L:
        a = np.load(EXT+'/sup2/raw/'+f)
        fl = a.dtype.kind == 'f'
        a = a.astype(float)
        if not fl: a[:, :2] /= 1e5; a[:, 2:4] /= 1e4; a[:, 4] /= 1e2
        P.append(a[a[:, 4] > 0])
    a = np.concatenate(P)
    ra = np.mod(a[:, 0], 360.)
    nor = (ra > 95) & (ra < 285)
    b = a[:, 5].astype(int)-1
    R = np.array([[.836, .771, .741, .621], [.844, .778, .748, .626]])
    mm = np.array([[-.00923, -.01895, -.04004, -.03733], [-.0133, -.0226, -.0367, -.0572]])
    K = (R*(1+mm))[np.where(nor, 0, 1), b]
    print('files', len(L), 'bins', np.bincount(b), 'north', nor.sum())
    store('decade', ra, a[:, 1], a[:, 2]/K, sg*a[:, 3]/K, a[:, 4]*K**2, b)
