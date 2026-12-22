"""WFI2 second program: shared pieces (catalogue readers, width fit, law).
Written from FROZEN_CRITERIA.md and AMENDMENT_A1.md alone."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['VECLIB_MAXIMUM_THREADS'] = '1'
import sys, tempfile, warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)   # Accelerate raises false matmul flags on this Mac
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
CACHE = os.environ.get('WFI2_CACHE', os.path.join(tempfile.gettempdir(), 'wfi2_blind'))
os.makedirs(CACHE, exist_ok=True)
SKYF = os.path.join(REPO, '_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits')
SIMF = os.path.join(REPO, '_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin')
C = 299792.458
G = 4.30091e-6            # kpc (km/s)^2 / Msun
AREA = 3833.0             # deg^2
SAMPLES = [('near', 0.02, 0.09, 9.5), ('far', 0.09, 0.15, 10.0), ('deep', 0.15, 0.20, 10.3)]
BLUE_BINS = [(10.6, 10.9), (10.9, 11.2), (11.2, 11.7)]
RED_BINS = [(round(10.3 + .15 * i, 2), round(10.45 + .15 * i, 2)) for i in range(8)] + [(11.5, 11.7)]
QUOTED_HOSTS = [[2251, 1113, 259], [6891, 3423, 887], [10659, 5185, 1337]]
QUOTED_COMP = [[.142, .409, .822], [.089, .243, .449], [.044, .124, .304]]

# ---- distances for the sky: flat, H0 70, matter 0.3
_zg = np.linspace(0, .6, 6001)
_e = 1 / np.sqrt(.3 * (1 + _zg) ** 3 + .7)
_dc = np.concatenate([[0], np.cumsum((_e[1:] + _e[:-1]) / 2 * np.diff(_zg))]) * C / 70.


def dcom(z):
    return np.interp(z, _zg, _dc)          # Mpc


def dang(z):
    return dcom(z) / (1 + z)


def volume(z1, z2):
    return AREA / 41252.96 * 4 * np.pi / 3 * (dcom(z2) ** 3 - dcom(z1) ** 3)


# ---- velocity bins: 20 km/s to 1000, 100 above, on |dv|
EDGES = np.concatenate([np.arange(0, 1000, 20.), np.arange(1000, 1501, 100.)])
NB = len(EDGES) - 1


def edges_for(window):
    return EDGES[EDGES <= window + .1]


def fit_width(H, window=1500., iters=60):
    """Multinomial likelihood fit of Gaussian (mean 0) + flat floor to histograms H (..., nbin) of |dv|.
    Returns sigma, floor share, information on ln sigma."""
    ed = edges_for(window)
    H = np.asarray(H, float)
    shp = H.shape[:-1]
    H = H.reshape(-1, H.shape[-1])[:, :len(ed) - 1]
    N = H.sum(1)
    u = np.diff(ed) / ed[-1]

    def prob(s):
        s = s[:, None]
        z = erf(ed[None, :] / (np.sqrt(2) * s))
        nrm = z[:, -1:]
        g = np.diff(z, axis=1) / nrm
        # d/dln s of erf(x/(sqrt2 s)) = -sqrt(2/pi) x/s exp(-x^2/2s^2)
        d = -np.sqrt(2 / np.pi) * ed[None, :] / s * np.exp(-.5 * (ed[None, :] / s) ** 2)
        dg = np.diff(d, axis=1) / nrm - g * d[:, -1:] / nrm
        return g, dg
    sg = np.exp(np.linspace(np.log(50), np.log(700), 28))
    fg = np.array([.02, .1, .2, .35, .5, .7])
    g0, _ = prob(sg)
    P = (1 - fg[:, None, None]) * g0[None] + fg[:, None, None] * u
    LL = H @ np.log(np.clip(P, 1e-300, None)).reshape(-1, H.shape[1]).T
    k = LL.argmax(1)
    f = fg[k // len(sg)].copy()
    ls = np.log(sg[k % len(sg)])
    ok = N > 0
    for it in range(iters):
        g, dg = prob(np.exp(ls))
        p = np.clip((1 - f)[:, None] * g + f[:, None] * u, 1e-300, None)
        ds = (1 - f)[:, None] * dg
        df = u - g
        r = H / p
        Ss = (r * ds).sum(1)
        Sf = (r * df).sum(1)
        Iss = N * (ds * ds / p).sum(1) + 1e-12
        Iff = N * (df * df / p).sum(1) + 1e-12
        Isf = N * (ds * df / p).sum(1)
        det = np.clip(Iss * Iff - Isf ** 2, 1e-30, None)
        dl = (Iff * Ss - Isf * Sf) / det
        dF = (Iss * Sf - Isf * Ss) / det
        edge = (f <= 1e-9) & (Sf <= 0)
        dl = np.where(edge, Ss / Iss, dl)
        dF = np.where(edge, 0., dF)
        dl = np.clip(dl, -.3, .3)
        dF = np.clip(dF, -.2, .2)
        ls = np.clip(ls + dl, np.log(15), np.log(1500))
        f = np.clip(f + dF, 0, .98)
        if np.all(((np.abs(dl) < 1e-6) & (np.abs(dF) < 1e-6)) | ~ok):
            break
    s = np.where(ok, np.exp(ls), np.nan)
    return s.reshape(shp), f.reshape(shp), (det / Iff).reshape(shp)


# ---- the law
def a0_kpc(foot):
    """a0 = (1/2) c sqrt(G rho) in (km/s)^2/kpc."""
    H0 = 67.4 / 1000.                       # km/s/kpc
    rho = 3 * H0 ** 2 / (8 * np.pi * G) * (.685 if foot == 'canonical' else 1.)
    return .5 * C * np.sqrt(G * rho)


FOOT = ('canonical', 'alt')
A0 = {k: a0_kpc(k) for k in FOOT}


def law_mass(Mb, r, foot):
    """Mass (Msun) whose Newtonian pull at r (kpc) equals the law's pull of baryons Mb."""
    gn = G * Mb / r ** 2
    g = gn / 2 + np.sqrt(gn ** 2 / 4 + gn * A0[foot])
    return g * r ** 2 / G


# ---- catalogues
def load_sky():
    fn = os.path.join(CACHE, 'sky.npz')
    if not os.path.exists(fn):
        from astropy.io import fits
        d = fits.open(SKYF, memmap=True)[1].data
        out = {k: np.array(d[c]).astype(t) for k, c, t in (
            ('ra', 'RA', 'f8'), ('dec', 'DEC', 'f8'), ('z', 'Z', 'f8'), ('m', 'LOGMSTAR', 'f8'),
            ('q', 'QUIESCENT', '?'), ('flag', 'Z_ASSIGNED_FLAG', 'i4'), ('gr', 'G_R', 'f8'), ('r', 'APP_MAG_R', 'f8'),
            ('Mr', 'ABS_MAG_R', 'f8'), ('L', 'L_GAL', 'f8'))}
        np.savez(fn, **out)
    f = np.load(fn)
    return {k: f[k] for k in f.files}


SIMDT = np.dtype([
    ('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'),
    ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'),
    ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'),
    ('obs_uv', 'f4'), ('empty', 'f4')])
BOX, HSIM, OMSIM, ASIM = 250., .678, .307, .842842
HZ = 100 * np.sqrt(OMSIM / ASIM ** 3 + 1 - OMSIM)    # km/s per physical Mpc/h


def load_sim(lmin=8.8):
    fn = os.path.join(CACHE, 'sim_cut.npy')
    if not os.path.exists(fn):
        c = np.memmap(SIMF, dtype=SIMDT, mode='r')
        s = (np.array(c['obs_sm']) > 10 ** lmin) & ((np.array(c['flags']) & 16) == 0)
        np.save(fn, np.array(c[s]))
    return np.load(fn)


def measured(flag):
    return (flag == 0) | (flag == -1)
