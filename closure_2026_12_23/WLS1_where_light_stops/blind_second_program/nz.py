"""DECADE source distances: hemisphere 0 north, 1 south."""
from common import *
from astropy.io import fits
def nzbins(h):
    t = fits.getdata(EXT+'/decade_nz/'+('2pt_decade_ngc_20241128.fits', '2pt_decade_sgc_20250218.fits')[h], 'nz_source')
    n = np.array([t['BIN%d' % b] for b in (1, 2, 3, 4)], float)
    return np.array(t['Z_LOW'], float), np.array(t['Z_HIGH'], float), n/n.sum(1, keepdims=True)
def beta(z, h):
    """mean D_ls/D_s, [lens, bin]; each step of the distribution split in ten"""
    zg = np.linspace(0, .31, 311)
    lo, hi, n = nzbins(h)
    u = (np.arange(10)+.5)/10
    zs = lo[:, None]+(hi-lo)[:, None]*u
    r = np.maximum(0, 1-chi(zg)[:, None, None]/np.maximum(chi(zs), 1e-3)[None]).mean(-1)     # [zg, step]
    T = r@n.T
    return np.stack([np.interp(z, zg, T[:, b]) for b in range(4)], -1)
if __name__ == '__main__':
    print(beta(np.array([.03, .1, .2, .25]), 0), beta(np.array([.03, .1, .2, .25]), 1))
