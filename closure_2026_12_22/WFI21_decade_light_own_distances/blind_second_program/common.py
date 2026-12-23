"""Shared pieces of the blind second program. Run from the repository's root."""
import ctypes, glob, os, subprocess, threading
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.relpath(__file__))
BIG = '_external_data/wfi21_blind/'
EDGE = np.array([60, 75, 95, 120, 150, 190, 240, 300.]); NR = 7
CL = np.array([10.6, 10.9, 11.2, 11.7]); ZMAX = np.array([.20, .25, .30]); ZMIN = .05
RESP = {0: np.array([.836, .771, .741, .621]), 1: np.array([.844, .778, .748, .626])}   # 0 north, 1 south
MB = {0: np.array([-.00923, -.01895, -.04004, -.03733]), 1: np.array([-.0133, -.0226, -.0367, -.0572])}
ZERR = np.array([[.0163, .0139, .0101, .0117], [.0161, .0140, .0101, .0117]])
ZPUB = np.array([.3304, .5079, .7177, .9106])
CK = 299792.458; H0 = 70.; OM = .3
_z = np.linspace(0, 8, 80001); _e = 1/np.sqrt(OM*(1+_z)**3+1-OM)
_chi = np.concatenate([[0], np.cumsum((_e[1:]+_e[:-1])/2)*(_z[1]-_z[0])])*CK/H0
def chi(z): return np.interp(z, _z, _chi)
def DA(z): return chi(z)/(1+z)
def kpcdeg(z): return DA(z)*1e3*np.pi/180
G = 4.30091e-3                      # pc (km/s)^2 / Msun
FAC = 4*np.pi*G/CK**2*1e6           # 1/Sigma_c [pc^2/Msun] = FAC * Dl[Mpc] * Dls/Ds
def south(ra): return ((ra < 95) | (ra > 285)).astype(int)
def _nz():
    out = {}
    for k, s in ((0, 'ngc'), (1, 'sgc')):
        t = fits.getdata(glob.glob(f'_external_data/decade_nz/2pt_decade_{s}_*.fits')[0], 'nz_source')
        out[k] = (np.array(t['Z_MID'], float), [np.array(t[f'BIN{i}'], float) for i in (1, 2, 3, 4)])
    return out
NZ = _nz(); FZ = np.arange(0.0025, 5.2, .005); ZL = np.linspace(.04, .31, 109)
def fine(reg, b):
    z, n = NZ[reg]; y = np.interp(FZ, z, n[b], left=0, right=0); return y/y.sum()
def table(shift=0.):
    """<1/Sigma_c> per region, bin, lens distance; shift: number or array [region,4]"""
    s = np.broadcast_to(np.asarray(shift, float), (2, 4)); T = np.zeros((2, 4, len(ZL)))
    for r in (0, 1):
        for b in range(4):
            p = fine(r, b); zs = FZ+s[r, b]; ok = zs > 0; cs = chi(np.where(ok, zs, 0))
            for j, zl in enumerate(ZL):
                q = ok & (zs > zl); T[r, b, j] = FAC*DA(zl)*(p[q]*(1-chi(zl)/cs[q])).sum()
    return T
def scinv(z, reg, shift=0.):
    T = table(shift); out = np.zeros((len(z), 4))
    for r in (0, 1):
        q = reg == r
        for b in range(4): out[q, b] = np.interp(z[q], ZL, T[r, b])
    return out
def lib():
    so = BIG+'lens_sums.so'; c = HERE+'/lens_sums.c'
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(c):
        subprocess.check_call(['cc', '-O3', '-shared', '-fPIC', '-o', so, c])
    return ctypes.CDLL(os.path.abspath(so))
def P(a): return a.ctypes.data_as(ctypes.c_void_p)
def C_(a, t=float): return np.ascontiguousarray(a, t)
def sources():
    return {k: np.load(BIG+'s_'+k+'.npy', mmap_mode='r') for k in ('start', 'ra', 'dec', 'g1', 'g2', 'w', 'bin')}
def sums(S, ra, dec, z, slot, nslot, g=None, nth=6):
    """out[slot,bin,ring,(w et, w ex, w)]"""
    l = lib(); g1, g2 = (S['g1'], S['g2']) if g is None else g
    ra, dec, k, slot = C_(ra), C_(dec), C_(kpcdeg(z)), C_(slot, np.int64)
    parts = np.array_split(np.arange(len(ra)), nth); outs = [np.zeros((nslot, 4, NR, 3)) for _ in parts]
    def go(p, o):
        a = [ra[p], dec[p], k[p], slot[p]]
        l.sums(ctypes.c_long(len(p)), P(a[0]), P(a[1]), P(a[2]), NR, P(EDGE), P(S['start']), P(S['ra']), P(S['dec']),
               P(g1), P(g2), P(S['w']), P(S['bin']), P(a[3]), P(o))
    t = [threading.Thread(target=go, args=x) for x in zip(parts, outs)]
    [x.start() for x in t]; [x.join() for x in t]
    return sum(outs)
