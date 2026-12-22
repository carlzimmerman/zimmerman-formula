#!/usr/bin/env python3
"""GOC2, blind second program. Written from FROZEN_CRITERIA.md alone; the first program (goc2_*, AMENDMENT*, RESULT*, cache) was not opened.
From the blind program of GOC1 (blind.py there) come the ideas for the pressure of the gas shells, the concentration and the reading of the catalogue; everything is written anew here
for this map and checked against direct integration, direct planting and healpy.

Stages, in order (intermediate arrays go to the folder named by BLIND2_TMP; no stage needs more than 4 processes or about a minute):
  geometry ; cut ; mask 0 11 ; mask 11 99 ; maskinfo ; filter ; kernel ; operator ; sample ; brute        the map, the filter, the response of the rings, the sample
  mock m m+1 (m = 0 .. 23, planted gas) ; mock m m+1 null (m = 100 .. 136, the map alone) ; mocksum ; null      empty sky: known answers, power, null
  rehearsal_map ; read rehearsal ; resp rehearsal base|high|m075|m110 ; base|vary|checks rehearsal              the whole way with planted gas
  resp real base|high|m075|m110 ; read real ; base real ; vary real ; checks real ; shift real 2                the clusters, read once with every choice above fixed
  act                                                                                                          check 4 (heavy clusters on the ACT map)
  extra                                                                                                        information thought of after the clusters had been read; moves no word

Choices where the criteria leave room (fixed before the clusters were read):
  good pixel: value not zero, more than 120 arcmin along the row from the first and last non-zero pixel of the row, Dec -70 to -42, not in a recognised replaced source;
  replaced sources: discs of 1.5 to 6 arcmin radius whose small-scale scatter (l 4,000-5,000 to 12,800) is far below that of the sky around, set to zero before the filter in map and model alike;
  beam 1.4 arcmin and the pixel window; the neighbours' term scales with P500 R500 of each cluster; X is the weighted mean of the clusters' own X-ray gas shares;
  covariance of the fit from the clusters' scatter about the fitted model, made anew in every resampling (chosen on the mocks: no bias; the simpler way is printed too);
  another true mass moves R500, the rings, P500 and the X-ray gas mass (as r^1.2), for light, medium and heavy alike;
  "5 sigma off": any ring of a cluster more than 5 times the sample's own robust scatter (at least the noise of empty places) from the fitted stack.
Information only. kappa = 1/2, 5.41 and L* are FITTED; no number here uses a0.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys
import json
import time
import gzip
import tempfile
import numpy as np
import scipy.fft as sfft

_trap = getattr(np, "trapezoid", None) or np.trapz
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CAT = os.path.join(REPO, "_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits")
EXT = os.path.abspath(os.path.join(REPO, "..", "_external_data"))
SPT = os.path.join(EXT, "spt3g_d1_ymap", "spt3g_d1_ymap_mv_full_nside8192.fits.gz")
TMP = os.environ.get("BLIND2_TMP", os.path.join(tempfile.gettempdir(), "blind2"))
JS = os.path.join(HERE, "blind2.json")
NW = 4

# ================================================================ HEALPix rings, own formulas
NSIDE = 8192
NPIX = 12 * NSIDE ** 2
DEC_LO, DEC_HI = -72.0, -40.5          # rings kept
RA_LO, RA_HI = 300.0, 422.5            # segment of every ring kept (422.5 = 62.5); the field is RA 310 to 52.5


def ring_info(i):
    """ring number i = 1 .. 4 NSIDE - 1 from the north pole: number of pixels, first pixel, declination (deg), RA of the first pixel (deg)"""
    i = np.asarray(i, dtype=np.int64)
    n = np.where(i < NSIDE, 4 * i, np.where(i > 3 * NSIDE, 4 * (4 * NSIDE - i), 4 * NSIDE))
    k = 4 * NSIDE - i
    first = np.where(i < NSIDE, 2 * i * (i - 1), np.where(i > 3 * NSIDE, NPIX - 2 * k * (k + 1), 2 * NSIDE * (NSIDE - 1) + (i - NSIDE) * 4 * NSIDE))
    # z = sin(dec); in the caps the co-latitude comes from sin(theta/2) = i / (sqrt(6) NSIDE), exact near the pole too
    cap = np.degrees(2 * np.arcsin(np.minimum(np.minimum(i, k) / (np.sqrt(6.) * NSIDE), 1.)))
    z = 4 / 3. - 2 * i / (3. * NSIDE)
    dec = np.where(i < NSIDE, 90 - cap, np.where(i > 3 * NSIDE, cap - 90, np.degrees(np.arcsin(np.clip(z, -1, 1)))))
    half = np.where((i >= NSIDE) & (i <= 3 * NSIDE), (i - NSIDE) % 2 == 0, True)
    return n, first, dec, np.where(half, 0.5, 0.0) * 360. / n


class Rows:
    """the kept segments: row k holds pixels j0[k] .. j0[k] + nj[k] - 1 (counted from RA = 0, may run past n), stored from off[k] on"""

    def __init__(self):
        i = np.arange(1, 4 * NSIDE)
        n, first, dec, ra0 = ring_info(i)
        k = (dec >= DEC_LO) & (dec <= DEC_HI)
        self.ring, self.n, self.first, self.dec, self.ra0 = i[k], n[k], first[k], dec[k], ra0[k]
        self.step = 360. / self.n                                         # degrees of RA between neighbours
        self.j0 = np.ceil((RA_LO - self.ra0) / self.step - 1e-9).astype(np.int64)
        j1 = np.floor((RA_HI - self.ra0) / self.step + 1e-9).astype(np.int64)
        self.nj = j1 - self.j0 + 1
        self.off = np.concatenate([[0], np.cumsum(self.nj)])
        self.nr = len(self.n)
        self.size = int(self.off[-1])

    def ra(self, k):
        """RA in degrees, 300 .. 422.5, of the pixels of row k"""
        return self.ra0[k] + self.step[k] * (self.j0[k] + np.arange(self.nj[k]))

    def rows_of(self, d1, d2):
        """row numbers with declination between d1 and d2 (rows run from north to south)"""
        a = np.searchsorted(-self.dec, -d2, side="left")
        b = np.searchsorted(-self.dec, -d1, side="right")
        return int(a), int(b)


_ROWS = None


def rows():
    global _ROWS
    if _ROWS is None:
        _ROWS = Rows()
    return _ROWS


# ---------------------------------------------------------------- constants (SI) and the catalogue's cosmology
G = 6.67430e-11
MSUN = 1.98847e30
MPC = 3.0856775814913673e22
KEV = 1.602176634e-16
SIGT = 6.6524587321e-29
MEC2 = 510.99895                        # keV
H0, OM, FB = 70.0, 0.3, 0.156
MU, MUE = 0.59, 1.14                    # P_e = P_gas MU / MUE
F2S = 2.354820045
PIXSIDE = 60 * np.degrees(np.sqrt(4 * np.pi / NPIX))                  # arcmin
BEAM = np.sqrt(1.4 ** 2 + F2S ** 2 * PIXSIDE ** 2 / 12)              # 1.4 arcmin FWHM and the pixel window (square pixel, second moment side^2/12)

EDG = np.array([0, .25, .5, .75, 1, 1.25, 1.5, 1.85, 2.25, 2.75, 3.35, 4, 5, 6, 7, 8.])
NA = len(EDG) - 1
XM = 0.5 * (EDG[1:] + EDG[:-1])
SHELLS = np.array([0, .3, 1, 2, 4.])
XCUT = 2.4
# nodes in x = r / R500 on which circular profiles are held (linear between them)
NODES = np.unique(np.round(np.concatenate([np.arange(0, .3, .01), np.arange(.3, 1.2, .02), np.arange(1.2, 2.5, .04), np.arange(2.5, 4.6, .06), np.arange(4.6, 8.8, .12),
                                           np.geomspace(8.8, 130, 28)]), 5))
NN = len(NODES)


def E2(z):
    return OM * (1 + np.asarray(z, float)) ** 3 + 1 - OM


def da_mpc(z):
    """angular diameter distance, flat, H0 = 70, Om = 0.3"""
    z = np.atleast_1d(np.asarray(z, float))
    u, w = np.polynomial.legendre.leggauss(40)
    return 299792.458 / H0 * (0.5 * z * (w / np.sqrt(E2(0.5 * z[:, None] * (u + 1)))).sum(1)) / (1 + z)


def r500_mpc(M, z):
    rc = 3 * (H0 * 1e3 / MPC) ** 2 * E2(z) / (8 * np.pi * G)
    return (3 * np.asarray(M, float) * MSUN / (4 * np.pi * 500 * rc)) ** (1 / 3.) / MPC


def p500_kev(M, z):
    return 1.65e-3 * E2(z) ** (4 / 3.) * (np.asarray(M, float) / 3e14) ** (2 / 3.)


def yunit(M, z):
    """sigma_T / (m_e c^2) P500 R500, in the map's units of 1e-6"""
    return 1e6 * SIGT * (p500_kev(M, z) * 1e6) * (r500_mpc(M, z) * MPC) / MEC2


def g_nfw(u):
    u = np.asarray(u, float)
    return np.where(u < 1e-3, u * u / 2 - 2 * u ** 3 / 3 + 0.75 * u ** 4, np.log1p(u) - u / (1 + u))


def mfun(x, c):
    """mass inside x R500 over M500"""
    return g_nfw(c * np.asarray(x, float)) / g_nfw(c)


def dmfun(x, c):
    return c * c * x / (1 + c * x) ** 2 / g_nfw(c)


# electron pressure of a gas shell with share 1: P(x) / P500 = C0 int_{x' > x, shell} m m' / x'^4 dx'
C0 = float(MU / MUE * FB * G * (1e14 * MSUN) ** 2 / (4 * np.pi * (r500_mpc(1e14, 0.1) * MPC) ** 4) / KEV / 1e6 / p500_kev(1e14, 0.1))
_GLU, _GLW = np.polynomial.legendre.leggauss(96)


def proj_shell(b, a, B, c):
    """y / yunit of a shell a < x < B with share 1: gas at x' presses alike on all inside it, chord 2 sqrt(x'^2 - b^2)"""
    b = np.maximum(np.atleast_1d(np.asarray(b, float)), 1e-5)
    out = np.zeros_like(b)
    ok = b < B
    bb = b[ok]
    u0, u1 = np.arccosh(np.maximum(a / bb, 1.0)), np.arccosh(B / bb)
    u = 0.5 * (u1 - u0)[:, None] * _GLU + 0.5 * (u1 + u0)[:, None]
    x, t = bb[:, None] * np.cosh(u), bb[:, None] * np.sinh(u)
    out[ok] = 2 * C0 * 0.5 * (u1 - u0) * (mfun(x, c) * dmfun(x, c) / x ** 4 * t * t * _GLW).sum(1)
    return out


def proj_shell_bracket(b, a, B, c, g):
    """the same with the thermal part g(x) of the pressure: the pressure itself is summed along the line of sight"""
    x = np.unique(np.concatenate([np.geomspace(1e-4, B, 3000), np.linspace(max(a, 1e-4), B, 2000)]))
    f = np.where((x >= a) & (x <= B), mfun(x, c) * dmfun(x, c) / x ** 4, 0.)
    P = C0 * np.concatenate([np.cumsum((0.5 * (f[1:] + f[:-1]) * np.diff(x))[::-1])[::-1], [0.]]) * g(x)
    b = np.maximum(np.atleast_1d(np.asarray(b, float)), 1e-3)
    out = np.zeros_like(b)
    ok = b < B
    bb = b[ok]
    s1 = np.arcsinh(np.sqrt(B * B - bb * bb) / bb)
    s = 0.5 * s1[:, None] * (_GLU + 1)
    out[ok] = 2 * 0.5 * s1 * (np.interp(bb[:, None] * np.cosh(s), x, P, right=0.) * bb[:, None] * np.cosh(s) * _GLW).sum(1)
    return out


def x200m(c, z):
    """R200m / R500c of the halo"""
    from scipy.optimize import brentq
    omz = OM * (1 + z) ** 3 / E2(z)
    return brentq(lambda x: 500 * mfun(x, c) / x ** 3 - 200 * omz, 0.5, 20)


def nelson(c, z):
    """thermal part of the pressure, Nelson, Lau & Nagai 2014: 0.452 (1 + exp(-(r / 0.841 r200m)^1.628))"""
    q = 0.841 * x200m(c, z)
    return lambda x: 0.452 * (1 + np.exp(-(np.asarray(x) / q) ** 1.628))


_COSMO = None


def cosmo():
    global _COSMO
    if _COSMO is None:
        from colossus.cosmology import cosmology
        _COSMO = cosmology.setCosmology("goc2_blind", params=dict(flat=True, H0=H0, Om0=OM, Ob0=FB * OM, sigma8=0.81, ns=0.965), persistence="")
    return _COSMO


def c500_dj19(M, z):
    cosmo()
    from colossus.halo import concentration
    return float(concentration.concentration(float(M) * H0 / 100., "500c", float(z), model="diemer19"))


_XI = {}


def proj_neighbours(b, r500, z, xcut=XCUT, lmax_com=100.):
    """2 int xi_lin dl in units of R500, nothing at three-dimensional radius below xcut; line of sight out to 100 comoving Mpc"""
    b = np.atleast_1d(np.asarray(b, float))
    key = round(float(z), 4)
    if key not in _XI:
        rg = np.geomspace(0.02, 400., 700)
        _XI[key] = (rg, cosmo().correlationFunction(rg * H0 / 100., float(z)))
    rg, xi = _XI[key]
    L = lmax_com / (1 + z) / r500
    q = np.maximum(b, 0.05)
    s0 = np.arcsinh(np.sqrt(np.maximum(xcut ** 2 - b ** 2, 0)) / q)
    s1 = np.arcsinh(L / q)
    s = 0.5 * (s1 - s0)[:, None] * _GLU + 0.5 * (s1 + s0)[:, None]
    l = q[:, None] * np.sinh(s)
    x = np.sqrt(l * l + (b * b)[:, None])
    return 2 * 0.5 * (s1 - s0) * (np.interp(x * r500 * (1 + z), rg, xi, right=0.) * q[:, None] * np.cosh(s) * _GLW).sum(1)


def smooth_at(xq, bg, Yg, sig):
    """circular profiles Yg[k, bg] (bg uniform from 0) through a Gaussian of sigma sig, at radii xq"""
    from scipy.special import i0e
    h = bg[1] - bg[0]
    out = np.zeros((len(Yg), len(xq)))
    for i, r in enumerate(xq):
        i0, i1 = max(int((r - 7 * sig) / h), 0), min(int((r + 7 * sig) / h) + 2, len(bg))
        if i0 >= len(bg):
            continue
        bb = bg[i0:i1]
        w = np.ones(len(bb))
        w[-1] = .5
        k = w * bb / sig ** 2 * np.exp(-(r - bb) ** 2 / (2 * sig ** 2)) * i0e(r * bb / sig ** 2) * h
        out[:, i] = (Yg[:, i0:i1] * k).sum(1)
    return out


THG = np.geomspace(2.2, 30., 34)       # theta500 (arcmin) at which smoothed profiles are tabulated


def profiles(c, r500, z, shells=SHELLS, xcut=XCUT, beam=None, g=None):
    """smoothed profiles at the nodes, [theta500 grid, k, node]: gas shells with share 1, then the neighbours' term"""
    beam = BEAM if beam is None else beam
    top = shells[-1] + 0.2 + 8 * beam / F2S / THG[0]
    h = 0.003
    bg = np.arange(0, top + h, h)
    if g is None:
        Y = np.array([proj_shell(bg, shells[k], shells[k + 1], c) for k in range(len(shells) - 1)])
    else:
        Y = np.array([proj_shell_bracket(bg, shells[k], shells[k + 1], c, g) for k in range(len(shells) - 1)])
    bn = np.arange(0, 12 + 0.01, 0.01)
    N = proj_neighbours(bn, r500, z, xcut)[None]
    far = proj_neighbours(NODES, r500, z, xcut)
    out = np.zeros((len(THG), len(shells), NN))
    near = NODES < 9
    for i, t in enumerate(THG):
        sig = beam / F2S / t
        k = NODES < shells[-1] + 7 * sig + .05
        out[i, :-1][:, k] = smooth_at(NODES[k], bg, Y, sig)
        out[i, -1] = far
        out[i, -1, near] = smooth_at(NODES[near], bn, N, sig)[0]
    return out


def at_theta(T, th):
    """linear in log theta500: [cluster, k, node]"""
    l = np.interp(np.log(th), np.log(THG), np.arange(len(THG)))
    i = np.minimum(l.astype(int), len(THG) - 2)
    f = (l - i)[:, None, None]
    return T[i] * (1 - f) + T[i + 1] * f



# ================================================================ output
def save(key, val):
    d = json.load(open(JS)) if os.path.exists(JS) else {}
    d[key] = val
    json.dump(d, open(JS, "w"), indent=1)


def load(key=None):
    d = json.load(open(JS)) if os.path.exists(JS) else {}
    return d if key is None else d.get(key)


def tmp(name):
    os.makedirs(TMP, exist_ok=True)
    return os.path.join(TMP, name)


# ================================================================ stages
def st_geometry():
    import healpy as hp
    print("== GEOMETRY ==")
    R = rows()
    rng = np.random.default_rng(1)
    pix = 60 * np.degrees(np.sqrt(4 * np.pi / NPIX))
    worst = 0.
    for k in rng.integers(0, R.nr, 4000):
        j = rng.integers(0, R.nj[k], 25)
        p = R.first[k] + (R.j0[k] + j) % R.n[k]
        lon, lat = hp.pix2ang(NSIDE, p, lonlat=True)
        ra = R.ra(k)[j]
        d = np.hypot((lat - R.dec[k]) * 60, ((lon - ra + 180) % 360 - 180) * 60 * np.cos(np.radians(lat))) / pix
        worst = max(worst, d.max())
    print("rows %d, declination %.3f to %.3f, pixels kept %d; pixel side %.4f arcmin" % (R.nr, R.dec[-1], R.dec[0], R.size, pix))
    print("100,000 pixel positions against healpy: largest distance %.2e pixel" % worst)
    # distances of all pixels of a few discs against healpy.query_disc
    bad = 0
    for _ in range(10):
        a0, d0 = rng.uniform(310, 412), rng.uniform(-69, -43)
        rad = 40 / 60.
        q = hp.query_disc(NSIDE, hp.ang2vec(a0, d0, lonlat=True), np.radians(rad), inclusive=False)
        k1, k2 = R.rows_of(d0 - rad - .02, d0 + rad + .02)
        got = []
        for k in range(k1, k2):
            r = sep_deg(R.ra(k), R.dec[k], a0, d0)
            j = np.where(r <= rad)[0]
            got.append(R.first[k] + (R.j0[k] + j) % R.n[k])
        got = np.sort(np.concatenate(got))
        bad = max(bad, len(np.setxor1d(got, np.sort(q))))
    print("pixels of 10 random discs of 40 arcmin against healpy.query_disc: at most %d pixels differ" % bad)
    save("geometry", dict(rows=int(R.nr), worst_pixel=float(worst), disc_pixels_differ=int(bad)))


def sep_deg(ra, dec, ra0, dec0):
    """angular distance in degrees"""
    d, d0 = np.radians(dec), np.radians(dec0)
    h = np.sin(0.5 * (d - d0)) ** 2 + np.cos(d) * np.cos(d0) * np.sin(0.5 * np.radians(np.asarray(ra) - ra0)) ** 2
    return 2 * np.degrees(np.arcsin(np.sqrt(np.minimum(h, 1))))


def st_cut():
    """stream the map, keep the segments; nothing unpacked is written except these"""
    R = rows()
    f = gzip.open(SPT, "rb")
    head = b""
    n_end = 0
    while n_end < 2:
        b = f.read(2880)
        head += b
        n_end += sum(b[i:i + 80].rstrip() == b"END" for i in range(0, 2880, 80))
    pos = 0                                                       # pixel number the stream stands at
    out = np.empty(R.size, np.float32)
    nz_before = 0
    first = int(R.first[0])
    chunk = 1 << 22
    while pos < first:                                            # everything north of the band: only counted
        m = min(chunk, first - pos)
        a = np.frombuffer(f.read(4 * m), ">f4")
        nz_before += int(np.count_nonzero(a))
        pos += m
    for k in range(R.nr):
        a = np.frombuffer(f.read(4 * int(R.n[k])), ">f4")
        j = (R.j0[k] + np.arange(R.nj[k])) % R.n[k]
        out[R.off[k]:R.off[k + 1]] = a[j]
        rest = np.ones(R.n[k], bool)
        rest[j] = False
        nz_before += int(np.count_nonzero(a[rest]))
        pos += int(R.n[k])
    while pos < NPIX:
        m = min(chunk, NPIX - pos)
        a = np.frombuffer(f.read(4 * m), ">f4")
        nz_before += int(np.count_nonzero(a))
        pos += m
    np.save(tmp("raw.npy"), out)
    print("== CUT == kept %d pixels (%.0f MB); non-zero pixels kept %d, non-zero pixels of the map left out %d; not finite %d"
          % (R.size, out.nbytes / 1e6, np.count_nonzero(out), nz_before, (~np.isfinite(out)).sum()))
    save("cut", dict(kept=int(R.size), nonzero=int(np.count_nonzero(out)), nonzero_left_out=nz_before))


# ================================================================ catalogue


def catalogue():
    from astropy.io import fits
    t = fits.getdata(CAT, 1)
    f = lambda n: np.array(t[n], float)
    c = dict(ra=f("RA"), dec=f("DEC"), z=f("BEST_Z"), pcont=f("PCONT"), M=f("M500") * 1e13, Mg=f("MGAS500") * 1e11, R=f("R500") / 1e3, cts=f("CTS500"))
    c["ra"] = np.where(c["ra"] < 200, c["ra"] + 360, c["ra"])      # 310 .. 412.5 across the field
    return c


# ================================================================ replaced sources: quiet discs, recognised on a whitened map
NB, MG = 256, 64                        # rows of a block, rows of margin
DXB = 0.43                              # arcmin, pixel of the block along RA
QUIET = {1.5: 0.055, 2.0: 0.14, 2.5: 0.20, 3.0: 0.25, 4.0: 0.33, 6.0: 0.48}   # radius (arcmin): mean square of the whitened map below this = quiet


def block(m, k0):
    """rows k0 - MG .. k0 + NB + MG - 1 brought to one common grid of RA (cubic interpolation along the row)"""
    from scipy.ndimage import map_coordinates
    R = rows()
    kk = np.clip(np.arange(k0 - MG, k0 + NB + MG), 0, R.nr - 1)
    d0 = R.dec[min(k0 + NB // 2, R.nr - 1)]
    da = DXB / 60 / np.cos(np.radians(d0))
    ra = np.arange(RA_LO + 0.05, RA_HI - 0.05, da)
    out = np.zeros((len(kk), len(ra)), np.float32)
    for i, k in enumerate(kk):
        x = (ra - R.ra0[k]) / R.step[k] - R.j0[k]
        out[i] = map_coordinates(np.array(m[R.off[k]:R.off[k + 1]], float), [x], order=3, mode="constant")
    dy = abs(np.diff(R.dec[kk])[MG:-MG].mean()) * 60
    return out, kk, ra, dy


def ells(shape, dy, dx):
    ly = sfft.fftfreq(shape[0], np.radians(dy / 60)) * 2 * np.pi
    lx = sfft.rfftfreq(shape[1], np.radians(dx / 60)) * 2 * np.pi
    return np.hypot(ly[:, None], lx[None, :])


def whiten(p, dy, dx=DXB):
    """flat noise power between l = 5000 and 12800 (rise from 4000), nothing elsewhere"""
    F = sfft.rfft2(p)
    L = ells(p.shape, dy, dx)
    bn = np.arange(0, 14000, 500)
    i = np.digitize(L.ravel(), bn) - 1
    P = np.bincount(i, (np.abs(F) ** 2).ravel(), minlength=len(bn))[:len(bn)] / np.maximum(np.bincount(i, minlength=len(bn))[:len(bn)], 1)
    W = np.zeros_like(L)
    k = (L > 4000) & (L < 12800)
    W[k] = np.sqrt(np.clip((L[k] - 4000) / 1000, 0, 1) / np.interp(L[k], bn + 250, P))
    return sfft.irfft2(F * W.astype(np.float32), s=p.shape)


def disc_mean(q, dy, dx, rad):
    ny, nx = q.shape
    d = (np.hypot(((np.arange(ny) - ny // 2) * dy)[:, None], ((np.arange(nx) - nx // 2) * dx)[None, :]) <= rad).astype(np.float32)
    d /= d.sum()
    return sfft.irfft2(sfft.rfft2(q.astype(np.float32)) * sfft.rfft2(sfft.ifftshift(d)), s=q.shape)


def quiet_block(m, k0):
    p, kk, ra, dy = block(m, k0)
    h = whiten(p, dy)
    inn = (ra > 315) & (ra < 405)
    g = np.arange(0, len(kk), 32)
    lev = np.array([1.4826 * np.median(np.abs(h[i:i + 32][:, inn])) for i in g])
    lev = np.interp(np.arange(len(kk)), g + 15.5, lev)
    c2 = np.minimum((h / np.maximum(lev, 1e-30)[:, None]) ** 2, 12.).astype(np.float32)
    mk = np.zeros(p.shape, bool)
    for r, th in QUIET.items():
        hit = disc_mean(c2, dy, DXB, r) < th
        if hit.any():
            mk |= disc_mean(hit, dy, DXB, r) > 0.3 / (np.pi * r * r / (dy * DXB))
    return mk, kk, ra, lev


GOOD_DEC = (-70.0, -42.0)
FADE = 120.                             # arcmin from the first / last non-zero pixel of a row; the map fades in over this width


def st_mask(b0="0", b1="99"):
    """bit 1: the release has a value; bit 2: not on the fade at the border; bit 4: replaced source"""
    R = rows()
    m = np.load(tmp("raw.npy"), mmap_mode="r")
    fn = tmp("flags.npy")
    f = np.load(fn) if os.path.exists(fn) and int(b0) > 0 else np.zeros(R.size, np.uint8)
    if int(b0) == 0:
        for k in range(R.nr):
            v = np.array(m[R.off[k]:R.off[k + 1]])
            nz = np.where(v != 0)[0]
            if len(nz) == 0:
                continue
            ra = R.ra(k)
            cd = np.cos(np.radians(R.dec[k])) * 60
            ok = ((ra - ra[nz[0]]) * cd > FADE) & ((ra[nz[-1]] - ra) * cd > FADE) & (GOOD_DEC[0] <= R.dec[k] <= GOOD_DEC[1])
            f[R.off[k]:R.off[k + 1]] = (v != 0) * 1 + ok * 2
    for k0 in range(0, R.nr, NB)[int(b0):int(b1)]:
        mk, kk, ra, lev = quiet_block(m, k0)
        for i in range(MG, MG + NB):
            k = kk[i]
            if k != k0 + i - MG:
                continue
            j = np.clip(np.rint((R.ra(k) - ra[0]) / (ra[1] - ra[0])).astype(int), 0, len(ra) - 1)
            f[R.off[k]:R.off[k + 1]] |= (mk[i][j] * 4).astype(np.uint8)
    np.save(fn, f)
    print("blocks %s to %s done" % (b0, b1))



def st_maskinfo():
    from scipy.ndimage import label
    print("== PIXELS ==")
    R = rows()
    f = np.load(tmp("flags.npy"), mmap_mode="r")
    apix = 4 * np.pi * (180 / np.pi) ** 2 / NPIX
    n = [int(((np.array(f) & b) == b).sum()) for b in (1, 2, 6)]
    print("area with a value %.0f deg^2, off the fade and Dec %.0f to %.0f: %.0f deg^2, of it on recognised replaced sources %.2f deg^2 (%.2f %%)" % (n[0] * apix, *GOOD_DEC, n[1] * apix, n[2] * apix, 100 * n[2] / n[1]))
    # count the discs: put the flags on a coarse grid row by row
    g = np.zeros((R.nr, 6000), bool)
    ra = np.linspace(RA_LO + .05, RA_HI - .05, 6000)
    for k in range(R.nr):
        j = np.clip(np.rint((ra - R.ra0[k]) / R.step[k]).astype(int) - R.j0[k], 0, R.nj[k] - 1)
        g[k] = (np.array(f[R.off[k]:R.off[k + 1]])[j] & 6) == 6
    lab, nd = label(g)
    k, i = np.nonzero(g)
    w = 60 * 60 * np.abs(np.gradient(R.dec))[k] * (ra[1] - ra[0]) * np.cos(np.radians(R.dec[k]))
    ar = np.bincount(lab[k, i], w, minlength=nd + 1)[1:]
    r = np.sqrt(ar / np.pi)
    r = r[r > 1]
    print("recognised discs in the good area: %d = %.2f per deg^2; equivalent radius (arcmin) 10, 50, 90 %%: %.1f %.1f %.1f, largest %.1f" % (len(r), len(r) / (n[1] * apix), *np.percentile(r, [10, 50, 90]), r.max()))
    save("mask", dict(area_value=n[0] * apix, area_good=n[1] * apix, area_replaced=n[2] * apix, discs=int(len(r)), radius_pct=[float(x) for x in np.percentile(r, [10, 50, 90])]))



# ================================================================ the filter in azimuthal number m
FILT = {"base": (230, 290), "high": (300, 360)}


def hm(n, band):
    """1 minus the low part: 0 for m <= lo, squared-cosine rise, 1 for m >= hi; m = 0 .. n // 2"""
    lo, hi = band
    m = np.arange(n // 2 + 1)
    return np.where(m <= lo, 0., np.where(m >= hi, 1., np.cos(0.5 * np.pi * (hi - m) / (hi - lo)) ** 2))


def filter_rows(v, band, keep=None, k1=0, k2=None):
    """v: values of the kept segments (all rows). Every ring is taken whole (zero outside the segment), modes m <= lo removed. keep: 0/1 weights put on first."""
    R = rows()
    k2 = R.nr if k2 is None else k2
    out = np.zeros(int(R.off[k2] - R.off[k1]), np.float32)
    for k in range(k1, k2):
        a, b = R.off[k], R.off[k + 1]
        n = int(R.n[k])
        x = np.zeros(n)
        q = np.array(v[a:b], float)
        if keep is not None:
            q = q * keep[a:b]
        j = R.j0[k] % n
        t = min(n - j, len(q))
        x[j:j + t] = q[:t]
        x[:len(q) - t] = q[t:]
        y = sfft.irfft(sfft.rfft(x) * hm(n, band), n)
        out[a - R.off[k1]:b - R.off[k1]] = np.concatenate([y[j:j + t], y[:len(q) - t]])
    return out


def _filter_job(a):
    fn, band, hole, k1, k2 = a
    m = np.load(fn, mmap_mode="r")
    if hole:
        f = np.load(tmp("flags.npy"), mmap_mode="r")
        keep = (np.array(f) & 4) == 0
    else:
        keep = None
    return filter_rows(m, band, keep, k1, k2)


def filter_file(fn_in, fn_out, band, hole=True):
    from multiprocessing import get_context
    R = rows()
    ed = np.linspace(0, R.nr, 4 * NW + 1).astype(int)
    with get_context("fork").Pool(NW) as p:
        o = p.map(_filter_job, [(fn_in, band, hole, ed[i], ed[i + 1]) for i in range(4 * NW)], chunksize=1)
    np.save(fn_out, np.concatenate(o))


def st_filter():
    """the released map with the recognised replaced sources set to zero, filtered; and for comparison with the release's own values left in"""
    filter_file(tmp("raw.npy"), tmp("filt_base.npy"), FILT["base"])
    filter_file(tmp("raw.npy"), tmp("filt_high.npy"), FILT["high"])
    filter_file(tmp("raw.npy"), tmp("filt_base_left.npy"), FILT["base"], hole=False)
    print("filtered maps written")



# ================================================================ rings on the map and the response of the rings to a circular picture
RMAX = 8.0
RPIC = 300.                             # arcmin: circular pictures reach this far (only the neighbours' term gets there)
_MM = {}


def mem(name):
    if name not in _MM:
        _MM[name] = np.load(tmp(name), mmap_mode="r")
    return _MM[name]


def disc(ra0, dec0, rad):
    """all pixels within rad (arcmin): index into the segments, distance (arcmin), offsets along RA and Dec (arcmin), row number"""
    R = rows()
    k1, k2 = R.rows_of(dec0 - rad / 60 - .01, dec0 + rad / 60 + .01)
    k = np.arange(k1, k2)
    cd = np.cos(np.radians(dec0))
    hw = np.degrees(np.arcsin(min(1., np.sin(np.radians(rad / 60)) / cd))) + .02
    a = np.ceil((ra0 - hw - R.ra0[k]) / R.step[k]).astype(np.int64)
    e = np.floor((ra0 + hw - R.ra0[k]) / R.step[k]).astype(np.int64)
    n = e - a + 1
    kk = np.repeat(k, n)
    j = np.arange(n.sum()) - np.repeat(np.concatenate([[0], np.cumsum(n)[:-1]]), n) + np.repeat(a, n)
    ra = R.ra0[kk] + R.step[kk] * j
    r = 60 * sep_deg(ra, R.dec[kk], ra0, dec0)
    q = r < rad
    kk, j, ra, r = kk[q], j[q], ra[q], r[q]
    loc = j - R.j0[kk]
    idx = np.where((loc >= 0) & (loc < R.nj[kk]), R.off[kk] + loc, -1)
    dx = (ra - ra0) * 60 * np.cos(np.radians(0.5 * (R.dec[kk] + dec0)))
    return idx, r, dx, (R.dec[kk] - dec0) * 60, kk


def flags_at(idx):
    f = mem("flags.npy")
    return np.where(idx >= 0, f[np.maximum(idx, 0)], 0)


def is_good(fl):
    """a value, off the fade, not on a replaced source"""
    return ((fl & 3) == 3) & ((fl & 4) == 0)


def coverage(a):
    """share of good pixels in every ring (no map value looked at)"""
    ra0, dec0, th = a
    idx, r, _, _, _ = disc(ra0, dec0, RMAX * th)
    j = np.searchsorted(EDG, r / th, side="right") - 1
    na = np.bincount(j, minlength=NA)[:NA]
    ng = np.bincount(j[is_good(flags_at(idx))], minlength=NA)[:NA]
    return ng / np.maximum(na, 1)


def rings(ra0, dec0, th, files=("filt_base.npy",), arrays=None):
    """per file: ring means over good pixels, all / north-south half / east-west half [3, ring], and the pixel scatter in x 5 to 8"""
    idx, r, dx, dy, _ = disc(ra0, dec0, RMAX * th)
    g = is_good(flags_at(idx))
    idx, x = idx[g], r[g] / th
    ew = np.abs(dx[g]) > np.abs(dy[g])
    j = np.searchsorted(EDG, x, side="right") - 1
    sel = (np.ones(len(j), bool), ~ew, ew)
    cnt = [np.maximum(np.bincount(j[s], minlength=NA)[:NA], 1) for s in sel]
    out = []
    for f in (arrays if arrays is not None else [mem(q) for q in files]):
        y = np.asarray(f[idx], float)
        out.append((np.array([np.bincount(j[s], y[s], minlength=NA)[:NA] / n for s, n in zip(sel, cnt)]), y[x >= 5].std()))
    return out


KOFF = 1700                             # the low-pass kernel is held out to this many pixels


def st_kernel():
    """low part of the filter as a kernel along each ring: K[row, distance in pixels] = (1/n) sum over m of (1 - H) exp(i m phi)"""
    R = rows()
    for nm, band in FILT.items():
        K = np.zeros((R.nr, KOFF), np.float32)
        for k in range(R.nr):
            n = int(R.n[k])
            K[k] = sfft.irfft((1 - hm(n, band)).astype(complex), n)[:KOFF]
        np.save(tmp("kern_%s.npy" % nm), K)
    print("kernels written")


def response(ra0, dec0, th, band="base", halves=False, rpic=RPIC, nodes=None, clean=False):
    """matrix [ring (x 3: all, north-south, east-west), node]: ring means of a circular picture f(r / theta500), held linear between nodes,
    after it has been cut like the map (replaced sources and everything outside the map to zero) and filtered like the map.
    mean over ring j of F(cut * picture) = sum over pixels of F(window j) * cut * picture, because the filter is its own transpose."""
    from scipy.sparse import csr_matrix
    nodes = NODES if nodes is None else nodes
    R = rows()
    rad = RMAX * th
    k1, k2 = R.rows_of(dec0 - rad / 60 - .01, dec0 + rad / 60 + .01)
    k = np.arange(k1, k2)
    nk = len(k)
    px = 60 * R.step[k] * np.cos(np.radians(R.dec[k]))                    # arcmin between neighbours of a row
    npic = int(np.ceil(rpic / px.min())) + 1
    nw = int(np.ceil(rad / px.min())) + 3
    n = np.arange(-npic, npic + 1)
    jc = np.rint((ra0 - R.ra0[k]) / R.step[k]).astype(np.int64)
    jj = jc[:, None] + n[None, :]
    r = 60 * sep_deg(R.ra0[k][:, None] + R.step[k][:, None] * jj, R.dec[k][:, None], ra0, dec0)
    loc = jj - R.j0[k][:, None]
    idx = np.where((loc >= 0) & (loc < R.nj[k][:, None]), R.off[k][:, None] + loc, -1)
    fl = flags_at(idx)
    keep = ((fl & 1) > 0) & ((fl & 4) == 0)
    if clean:
        keep[:] = True
    good = is_good(fl) & (r < rad)
    x = r / th
    jr = np.searchsorted(EDG, x, side="right") - 1
    if halves:
        dx = (R.step[k][:, None] * (jj - (ra0 - R.ra0[k])[:, None] / R.step[k][:, None])) * 60 * np.cos(np.radians(0.5 * (R.dec[k] + dec0)))[:, None]
        ew = np.abs(dx) > np.abs((R.dec[k] - dec0) * 60)[:, None]
        jr = np.where(ew, jr + NA, jr)
    nj = NA * (2 if halves else 1)
    cnt = np.bincount(jr[good], minlength=nj)[:nj].astype(float)
    D = npic + nw
    L = sfft.next_fast_len(2 * D + 1, real=True)
    ker = np.zeros((nk, L), np.float32)
    Kt = np.array(mem("kern_%s.npy" % band)[k1:k2, :D + 1])
    ker[:, :D + 1] = Kt
    ker[:, L - D:] = Kt[:, :0:-1]
    fk = sfft.rfft(ker, axis=1).real
    # sparse map from pixels to nodes
    kk = keep & (x < nodes[-1])
    xi = x[kk]
    b = np.clip(np.searchsorted(nodes, xi, side="right") - 1, 0, len(nodes) - 2)
    t = (xi - nodes[b]) / (nodes[b + 1] - nodes[b])
    npix = int(kk.sum())
    S = csr_matrix((np.concatenate([1 - t, t]), (np.concatenate([b, b + 1]), np.tile(np.arange(npix), 2))), shape=(len(nodes), npix))
    A = np.zeros((nj, len(nodes)))
    for j in range(nj):
        W = np.where(good & (jr == j), 1. / max(cnt[j], 1.), 0.).astype(np.float32)
        q = np.where(W.any(1))[0]                                          # rows this ring touches
        full = np.zeros((nk, len(n)), np.float32)
        full[q] = W[q] - sfft.irfft(sfft.rfft(W[q], L, axis=1) * fk[q], L, axis=1)[:, :len(n)]
        A[j] = S @ full[kk].astype(float)
    if halves:
        c1, c2 = cnt[:NA, None], cnt[NA:, None]
        return np.concatenate([(A[:NA] * c1 + A[NA:] * c2) / np.maximum(c1 + c2, 1), A])
    return A


def pool_map(f, jobs, chunk=2):
    from multiprocessing import get_context
    with get_context("fork").Pool(NW) as p:
        return p.map(f, jobs, chunksize=chunk)



# ================================================================ made-up clusters by a separate route


def brute_profile(M, z, th, c, shells, shares, thermal=None):
    """Beam-smoothed y (map units) of a made-up cluster against distance in arcmin; own route in SI, without the template code:
    density of an NFW halo, dP/dr = -rho G M / r^2 summed inwards, line-of-sight sums, then a two-dimensional convolution on a 0.12 arcmin grid."""
    from scipy.ndimage import gaussian_filter
    R = r500_mpc(M, z) * MPC
    top = shells[-1]
    x = np.concatenate([np.geomspace(3e-4, 0.05, 150, endpoint=False), np.linspace(0.05, top, 4000)])
    r = x * R
    rs = R / c
    rho = M * MSUN / (4 * np.pi * rs ** 3 * g_nfw(c)) / ((r / rs) * (1 + r / rs) ** 2)
    Mt = 4 * np.pi * rs ** 3 * (M * MSUN / (4 * np.pi * rs ** 3 * g_nfw(c))) * g_nfw(r / rs)
    s = np.asarray(shares, float)[np.clip(np.searchsorted(shells, x, side="right") - 1, 0, len(shares) - 1)]
    f = s * FB * rho * G * Mt / r ** 2
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(r)
    P = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.]]) * MU / MUE       # electrons, J / m^3
    if thermal is not None:
        P = P * thermal(x)
    l = np.concatenate([[0.], np.geomspace(2e-3, top, 500)])
    b = np.concatenate([np.linspace(0, 0.4, 80, endpoint=False), np.linspace(0.4, top, 400)])
    Pl = np.interp(np.sqrt(b[:, None] ** 2 + l[None, :] ** 2), x, P, left=P[0], right=0.)
    y = 2 * _trap(Pl, l * R, axis=1) * SIGT / (MEC2 * KEV) * 1e6
    h = 0.12 if th * top < 45 else 0.2
    sig = BEAM / F2S
    n = int((top * th + 6 * sig) / h) + 2
    g = np.arange(-n, n + 1) * h
    # each 0.12 arcmin cell: mean of 3 x 3 points, for the cusp in the middle
    q = np.zeros((2 * n + 1, 2 * n + 1))
    for ax in (-1, 0, 1):
        for ay in (-1, 0, 1):
            q += np.interp(np.hypot((g + ax * h / 3)[:, None], (g + ay * h / 3)[None, :]) / th, b, y, right=0.) / 9
    q = gaussian_filter(q, sig / h, truncate=6)
    line = np.sqrt(0.) + g[n:]
    prof = 0.5 * (q[n, n:] + q[n:, n])
    return line, np.where(line < line[-1] - h, prof, 0.)


def plant(v, ra0, dec0, line, prof):
    """add a circular picture to the array of segments v"""
    idx, r, _, _, _ = disc(ra0, dec0, line[-1])
    q = idx >= 0
    v[idx[q]] += np.interp(r[q], line, prof, right=0.).astype(v.dtype)


def random_good(rng, th, avoid=None, tries=20000):
    """a place in RA 310 to 412.5, Dec -70 to -42 with at least 90 % good pixels in every ring; avoid(ra, dec) = True refuses it"""
    for _ in range(tries):
        dec = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-70)), np.sin(np.radians(-42)))))
        ra = rng.uniform(310, 412.5)
        if avoid is not None and avoid(ra, dec):
            continue
        if coverage((ra, dec, th)).min() >= 0.9:
            return ra, dec
    raise RuntimeError("no place found")


def st_operator():
    """the response matrix against the plain way: picture on the pixels, cut, whole rings filtered, ring means"""
    print("== THE FILTER ON MODEL PICTURES ==")
    # 1. the filter against explicit sums over m
    R = rows()
    rng = np.random.default_rng(4)
    k = 3000
    n = int(R.n[k])
    v = np.zeros(R.size, np.float32)
    v[R.off[k]:R.off[k + 1]] = rng.normal(size=R.nj[k])
    y = filter_rows(v, FILT["base"], None, k, k + 1)
    ph = np.radians(R.ra(k))
    x = v[R.off[k]:R.off[k + 1]].astype(float)
    low = x.sum() / n * np.ones(len(x))
    for m in range(1, 290):
        w = 1. if m <= 230 else 1 - np.cos(0.5 * np.pi * (290 - m) / 60) ** 2
        c, s = (x * np.cos(m * ph)).sum(), (x * np.sin(m * ph)).sum()
        low += 2 * w / n * (c * np.cos(m * ph) + s * np.sin(m * ph))
    e1 = np.abs(y - (x - low)).max()
    print("one ring of noise (scatter 1): filter against explicit sums over m, largest difference %.1e" % e1)
    # 2. response matrix against planting, at random places, gas and neighbours' term
    fl = np.array(mem("flags.npy"))
    keep = ((fl & 4) == 0) & ((fl & 1) > 0)
    c0 = 2.6
    worst = []
    print("ring means of planted clusters (shares 0.41 to R500, 0.76 from 1 to 4), plain way / response matrix - 1 in %, then the difference in units of the central value (1e-4):")
    for M, z in ((1e14, .06), (1.2e14, .12), (2.2e14, .15), (2e14, .28), (6e14, .1), (5e14, .3)):
        th = float(np.degrees(r500_mpc(M, z) / da_mpc(z)[0]) * 60)
        ra, dec = random_good(rng, th)
        sh = [.41, .41, .76, .76]
        line, prof = brute_profile(M, z, th, c0, SHELLS, sh)
        v = np.zeros(R.size, np.float32)
        plant(v, ra, dec, line, prof)
        k1, k2 = R.rows_of(dec - 8 * th / 60 - .05, dec + 8 * th / 60 + .05)
        out = np.zeros(R.size, np.float32)
        out[R.off[k1]:R.off[k2]] = filter_rows(v, FILT["base"], keep, k1, k2)
        d = rings(ra, dec, th, arrays=[out])[0][0] / yunit(M, z)
        A = response(ra, dec, th, halves=True)
        T = profiles(c0, r500_mpc(M, z), z)
        Ti = at_theta(T, np.array([th]))[0]
        m = mm(A, mm(np.array(sh + [0.]), Ti)).reshape(3, NA)
        dd = (d - m) / abs(d[0, 0])
        worst.append(np.abs(dd).max())
        print("  M %.1e z %.2f theta500 %5.2f at %.1f %.1f: %s" % (M, z, th, ra, dec, " ".join("%+.1f" % (100 * q) for q in (d[0] / m[0] - 1)[:8])))
        for nm, q in zip(("all", "N-S", "E-W"), dd):
            print("       %s: %s" % (nm, " ".join("%+.0f" % (1e4 * u) for u in q)))
        print("       y / unit after the filter, all: %s" % " ".join("%.3f" % q for q in d[0]))
        print("       y / unit after the filter, N-S: %s" % " ".join("%.3f" % q for q in d[1]))
        print("       y / unit after the filter, E-W: %s" % " ".join("%.3f" % q for q in d[2]))
        # neighbours' term over the whole field, not cut at RPIC
        w = np.zeros(R.size, np.float32)
        for k in range(k1, k2):
            rr = 60 * sep_deg(R.ra(k), R.dec[k], ra, dec) / th
            w[R.off[k]:R.off[k + 1]] = np.interp(rr, NODES, Ti[-1], right=0.) if rr.max() < NODES[-1] else np.where(rr < NODES[-1], np.interp(rr, NODES, Ti[-1]), proj_neighbours(rr, r500_mpc(M, z), z))
        out[R.off[k1]:R.off[k2]] = filter_rows(w, FILT["base"], keep, k1, k2)
        d = rings(ra, dec, th, arrays=[out])[0][0][0]
        m = mm(A, Ti[-1]).reshape(3, NA)[0]
        print("       neighbours' term over the whole field / matrix: %s ; value %s" % (" ".join("%.3f" % q for q in d / m), " ".join("%.0f" % q for q in m)))
    print("largest difference: %.1e of the central value" % max(worst))
    save("operator", dict(filter_vs_sums=float(e1), response_vs_planting=float(max(worst))))



# ================================================================ the sample
MBIN = (("light", 0.5e14, 1.5e14), ("medium", 1.5e14, 2.5e14), ("heavy", 2.5e14, 1e18))


def sub(c, k):
    return {n: v[k] for n, v in c.items()}


def selected():
    c = catalogue()
    c["th"] = np.full(len(c["z"]), np.nan)
    k = (c["M"] > 0) & (c["z"] > 0) & (c["R"] > 0)
    c["th"][k] = 60 * np.degrees(c["R"][k] / da_mpc(c["z"][k]))
    k &= (c["pcont"] < 0.1) & (c["z"] > 0.04) & (c["z"] < 0.35) & (np.nan_to_num(c["th"]) > 2.5) & (c["Mg"] > 0) & (c["M"] >= 0.5e14)
    k &= (c["ra"] >= 310) & (c["ra"] <= 412.5) & (c["dec"] >= -70) & (c["dec"] <= -42)
    c["row"] = np.arange(len(c["z"]))
    return sub(c, k)


def st_sample():
    print("== THE SAMPLE ==")
    c = selected()
    q = c["R"] / r500_mpc(c["M"], c["z"])
    print("catalogue R500 over R500 from M500 (H0 70, Om 0.3): %.4f to %.4f" % (q.min(), q.max()))
    cov = np.array(pool_map(coverage, list(zip(c["ra"], c["dec"], c["th"]))))
    ok = cov.min(1) >= 0.9
    np.savez(tmp("sample.npz"), ok=ok, cov=cov, **c)
    out = {}
    for nm, lo, hi in MBIN + (("graded", 0.5e14, 2.5e14),):
        b = (c["M"] >= lo) & (c["M"] < hi)
        s61 = b & (c["dec"] < -61)
        out[nm] = [int(b.sum()), int((b & ok).sum()), int(s61.sum()), int((s61 & ok).sum())]
        print("  %-7s before the pixel cut %3d, after %3d ; south of Dec -61: %3d, after %3d" % (nm, *out[nm]))
    lost = ~ok
    inner = cov[:, :9].min(1) < .9
    print("  lost %d: %d of them in rings inside 2.75 R500; RA above 409: %d" % (lost.sum(), (lost & inner).sum(), (lost & (c["ra"] > 409)).sum()))
    save("sample", out)


def sample():
    d = np.load(tmp("sample.npz"))
    k = d["ok"]
    return {n: d[n][k] for n in d.files if n not in ("ok", "cov")}


def in_bin(c, nm):
    lo, hi = dict((b[0], b[1:]) for b in MBIN + (("graded", 0.5e14, 2.5e14),))[nm]
    return (c["M"] >= lo) & (c["M"] < hi)



# ================================================================ stack and fit


def mm(a, b):
    """matrix product; Apple's Accelerate raises false floating-point flags in matmul, so they are off and the result is checked"""
    with np.errstate(all="ignore"):
        o = a @ b
    if not np.isfinite(o).all():
        raise FloatingPointError("matrix product not finite")
    return o


def weights(M, z, th, rms):
    return (p500_kev(M, z) * r500_mpc(M, z) * th) ** 2 / rms ** 2


def gls(D, d, Ci):
    A = mm(mm(D.T, Ci), D)
    p = np.linalg.solve(A, mm(mm(D.T, Ci), d))
    r = d - mm(D, p)
    return p, float(mm(mm(r, Ci), r))


def fit_nonneg(D, d, Ci, ns):
    from scipy.optimize import lsq_linear
    Lc = np.linalg.cholesky(Ci).T
    A = mm(Lc, D)
    sc = np.sqrt((A ** 2).sum(0))
    p = lsq_linear(A / sc, mm(Lc, d), bounds=(np.r_[np.zeros(ns), np.full(D.shape[1] - ns, -np.inf)], np.inf)).x / sc
    r = d - mm(D, p)
    return p, float(mm(mm(r, Ci), r))


def share_between(p, c, shells, x1, x2):
    """gas between x1 and x2 over 0.156 of the total mass there"""
    lo, hi = np.maximum(shells[:-1], x1), np.minimum(shells[1:], x2)
    dm = np.where(hi > lo, mfun(np.maximum(hi, 1e-9), c) - mfun(np.maximum(lo, 1e-9), c), 0.)
    return (p[..., :len(shells) - 1] * dm).sum(-1) / dm.sum()


def stack_cov(E, w, m):
    """covariance of the weighted mean of the rows of E, row i drawn m[i] times"""
    q = w * m
    v = E - mm(q, E) / q.sum()
    return mm((v * (w * w * m)[:, None]).T, v) / q.sum() ** 2


def analyse(d, A, nboot=1000, seed=1, shells=SHELLS, cfac=1., cov="residual", xcut=XCUT, beam=None, use=None, neigh=True, nonneg=False, bracket=False, equal=False,
            phys_neigh=False, xratio=False, full=False, prof=None):
    """d: table with y [n, ring] in map units, rms, M, z, th, X (X-ray gas share); A [n, ring, node]: the response of the rings.
    Weighted mean of y / yunit, fitted with gas shells of constant share and the neighbours' term by generalised least squares.
    cov "residual": covariance of the stacked (y - model) from the clusters themselves, two rounds, made anew in every resampling (chosen on the mocks:
    no bias, errors close to the scatter between mocks); "simple": covariance of the resampled stacks, kept fixed; "diagonal": its diagonal.
    Errors from resampling whole clusters, the whole procedure repeated."""
    n = len(d["M"])
    M, z, th = d["M"], d["z"], d["th"]
    w = np.ones(n) if equal else weights(M, z, th, d["rms"])
    yu = yunit(M, z)
    use = np.ones(NA, bool) if use is None else use
    Y = (d["y"] / yu[:, None])
    Mm, zm = (w * M).sum() / w.sum(), (w * z).sum() / w.sum()
    c = c500_dj19(Mm, zm) * cfac
    P = profiles(c, r500_mpc(Mm, zm), zm, shells, xcut, beam, nelson(c, zm) if bracket else None) if prof is None else prof
    ns = len(shells) - 1
    Ti = np.einsum("irb,ikb->ikr", A, at_theta(P, th), optimize=True)          # cluster, component, ring
    if not neigh:
        Ti = Ti[:, :ns]
    elif phys_neigh:                                                            # one pressure for all, not one share of P500 R500
        Ti[:, ns] *= ((p500_kev(Mm, zm) * r500_mpc(Mm, zm)) / (p500_kev(M, z) * r500_mpc(M, z)))[:, None]
    nk = Ti.shape[1]
    Tu, Yu = Ti[:, :, use], Y[:, use]
    Tf = Tu.reshape(n, -1)
    rng = np.random.default_rng(seed)
    cnt = np.array([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nboot)], float)
    fixed = None
    if cov != "residual":
        C0_ = np.cov((mm(cnt * w, Yu) / mm(cnt, w)[:, None]).T)
        fixed = np.linalg.inv(np.diag(np.diag(C0_)) if cov == "diagonal" else C0_)

    def whole(m):
        q = w * m
        Ym, D = mm(q, Yu) / q.sum(), (mm(q, Tf) / q.sum()).reshape(nk, -1).T
        Ci = fixed
        if Ci is None:
            Ci = np.linalg.inv(stack_cov(Yu, w, m))
            for _ in range(2):
                p = gls(D, Ym, Ci)[0]
                Ci = np.linalg.inv(stack_cov(Yu - np.tensordot(p, Tu, (0, 1)), w, m))
        p, chi2 = fit_nonneg(D, Ym, Ci, ns) if nonneg else gls(D, Ym, Ci)
        return p, chi2, Ci

    p, chi2, Ci = whole(np.ones(n))
    pb = np.array([whole(m)[0] for m in cnt])
    x2 = shells[-1]
    sh = lambda q: (share_between(q, c, shells, 0, 1), share_between(q, c, shells, 1, 2), share_between(q, c, shells, 2, x2))
    (si, so, sf), (bi, bo, bf) = sh(p), sh(pb)
    if xratio:                                                                  # ratio of sums instead of the mean of the ratios
        X, Xb = (w * d["X"] * M).sum() / (w * M).sum(), mm(cnt * w, d["X"] * M) / mm(cnt * w, M)
    else:
        X, Xb = (w * d["X"]).sum() / w.sum(), mm(cnt * w, d["X"]) / mm(cnt, w)
    e = lambda q: float(np.std(q, ddof=1))
    o = dict(n=int(n), neff=float(w.sum() ** 2 / (w ** 2).sum()), M=float(Mm), z=float(zm), th=float((w * th).sum() / w.sum()), c500=float(c),
             s_in=float(si), e_in=e(bi), s_out=float(so), e_out=e(bo), s_far=float(sf), e_far=e(bf), X=float(X), e_X=e(Xb), S=float(so - X), e_S=e(bo - Xb),
             R=float(so / X), e_R=e(bo / Xb), A=float(p[ns]) if neigh else 0., e_A=e(pb[:, ns]) if neigh else 0.,
             chi2=float(chi2), dof=int(use.sum() - nk), shells=[float(v) for v in p[:ns]], e_shells=[float(v) for v in pb[:, :ns].std(0, ddof=1)],
             corr_in_out=float(np.corrcoef(bi, bo)[0, 1]), corr_out_far=float(np.corrcoef(bo, bf)[0, 1]))
    o["sig_S"] = o["S"] / o["e_S"]
    if full:
        Tm = np.tensordot(w, Ti, (0, 0)) / w.sum()
        o["_"] = dict(Ym=mm(w, Y) / w.sum(), C=stack_cov(Y, w, np.ones(n)), Ci=Ci, p=p, pb=pb, R=bo / Xb, S=bo - Xb, so=bo, si=bi, X=Xb, w=w, T=Ti, prof=P, model=mm(Tm.T, p))
    return o


def rr(g, h):
    """rise of the graded sample over the rise of the heavy one, both resampled on their own"""
    v = g["R"] / h["R"]
    b = g["_"]["R"] / h["_"]["R"]
    return dict(RR=float(v), e_RR=float(b.std(ddof=1)), sig_RR=float((v - 1) / b.std(ddof=1)), below1=float((b < 1).mean()), lo=float(np.percentile(b, 2.275)))


def word_of(S, sS, sRR, s_out, e_out):
    if S / sS >= 3 and sRR >= 2:
        return "SHORT ONLY INSIDE"
    if S / sS < 2 and (0.76 - s_out) / e_out >= 2:
        return "SHORT OUTSIDE TOO"
    return "UNDECIDED"


def line(nm, r):
    return ("%-8s n %3d (eff %3.0f) M %.2e z %.3f th %4.1f c %.2f | s_in %.3f +- %.3f  s_out %.3f +- %.3f  s_far %+.3f +- %.3f | X %.3f +- %.3f | S %+.3f +- %.3f = %+.1f sigma | R %.2f +- %.2f | chi2 %.1f / %d"
            % (nm, r["n"], r["neff"], r["M"], r["z"], r["th"], r["c500"], r["s_in"], r["e_in"], r["s_out"], r["e_out"], r["s_far"], r["e_far"], r["X"], r["e_X"], r["S"], r["e_S"], r["sig_S"], r["R"], r["e_R"], r["chi2"], r["dof"]))


# ================================================================ mocks and empty places


def _resp_job(a):
    return response(*a[:3], **a[3]).astype(np.float32)


def _ring_job(a):
    return rings(*a[:3], **a[3])


class Avoid:
    """refuses places where a circle of 2 R500 of the made-up cluster would touch the 2 R500 circle of any cluster of the catalogue"""

    def __init__(self, th):
        c = catalogue()
        t = np.where((c["R"] > 0) & (c["z"] > 0), 60 * np.degrees(np.maximum(c["R"], 0) / da_mpc(np.maximum(c["z"], 1e-3))), 3.0)
        k = (c["ra"] > 300) & (c["ra"] < 423) & (c["dec"] < -38)
        self.ra, self.dec, self.t, self.th = c["ra"][k], c["dec"][k], np.minimum(t[k], 60.), th

    def __call__(self, ra, dec):
        k = np.abs(self.dec - dec) < 4
        return bool((60 * sep_deg(self.ra[k], self.dec[k], ra, dec) < 2 * self.t[k] + 2 * self.th).any())


def _place_job(a):
    seed, th, empty = a
    rng = np.random.default_rng(seed)
    return random_good(rng, th, Avoid(th) if empty else None)


def places(c, seed, empty=True):
    """a random place for every cluster of the table"""
    return np.array(pool_map(_place_job, [((seed, i), c["th"][i], empty) for i in range(len(c["th"]))], chunk=8))


def xray_share(c):
    return c["Mg"] / (FB * c["M"])



def _brute_job(a):
    M, z, th = a
    c = c500_dj19(M, z)
    l, i = brute_profile(M, z, th, c, SHELLS, [1., 1., 0, 0])
    _, o = brute_profile(M, z, th, c, SHELLS, [0, 0, 1., 1.])
    return l, i, o


def st_brute():
    """beam-smoothed pictures of every cluster of the sample, gas inside R500 and gas from 1 to 4 R500 apart, each with the full share, by the separate route"""
    import pickle
    c = sample()
    cosmo()
    pickle.dump(pool_map(_brute_job, list(zip(c["M"], c["z"], c["th"])), chunk=4), open(tmp("brute.pkl"), "wb"))
    print("pictures of %d made-up clusters written" % len(c["M"]))


def _plant_part(a):
    """one part of the clusters planted into an empty map: only the touched rows come back"""
    which, idx, pos = a
    import pickle
    br = pickle.load(open(tmp("brute.pkl"), "rb"))
    v = np.zeros(rows().size, np.float32)
    for i in idx:
        plant(v, pos[i][0], pos[i][1], br[i][0], br[i][1 + which])
    fn = tmp("plant_%d_%d.npy" % (os.getpid(), idx[0]))
    np.save(fn, v)
    return fn


def plant_all(which, pos):
    v = np.zeros(rows().size, np.float32)
    for fn in pool_map(_plant_part, [(which, list(q), pos) for q in np.array_split(np.arange(len(pos)), NW)], chunk=1):
        v += np.load(fn)
        os.remove(fn)
    return v


def st_mock(m0, m1, kind="plant"):
    """the clusters of the sample at random places of the real map: ring means of the map alone, and (kind "plant") of the planted gas after cut and filter.
    kinds "plant" and "null": empty places; "any": any place"""
    c = sample()
    n = len(c["M"])
    for m in range(int(m0), int(m1)):
        pos = places(c, 1000 + m + (500000 if kind == "any" else 0), kind != "any")
        N = pool_map(_ring_job, [(p[0], p[1], t, {}) for p, t in zip(pos, c["th"])], chunk=8)
        A = np.array(pool_map(_resp_job, [(p[0], p[1], t, {}) for p, t in zip(pos, c["th"])]), np.float32)
        out = dict(pos=pos, noise=np.array([q[0][0] for q in N]), rms=np.array([q[0][1] for q in N]), A=A)
        if kind == "plant":
            for w, nm in ((0, "inside"), (1, "outside")):
                v = plant_all(w, pos)
                np.save(tmp("mockmap.npy"), v)
                filter_file(tmp("mockmap.npy"), tmp("mockmap_f.npy"), FILT["base"])
                _MM.pop("mockmap_f.npy", None)
                out[nm] = np.array([q[0][0] for q in pool_map(_ring_job, [(p[0], p[1], t, dict(files=("mockmap_f.npy",))) for p, t in zip(pos, c["th"])], chunk=8)])
        np.savez(tmp("mock_%s%03d.npz" % ({"plant": "", "null": "null_", "any": "any_"}[kind], m)), **out)
        print("mock %d done: %d places" % (m, n), flush=True)



SAMPLES = ("graded", "light", "medium", "heavy")
TRUTHS = (("null", 0., 0.), ("A", .41, .76), ("H", .41, .41), ("B", .41, .30))


def mock_files(kind=""):
    import glob
    return sorted(glob.glob(tmp("mock_%s[0-9]*.npz" % kind)))


def _mocksum_job(a):
    fn, i = a[:2]
    c = sample()
    c["X"] = xray_share(c)
    q = np.load(fn)
    out = {}
    planted = "inside" in q.files and len(a) == 2
    for nm in SAMPLES:
        k = in_bin(c, nm)
        d = sub(c, k)
        d["rms"] = q["rms"][k]
        A = q["A"][k].astype(float)
        w = weights(d["M"], d["z"], d["th"], d["rms"])
        if nm != "heavy":
            d["X"] = d["X"] * 0.41 / ((w * d["X"]).sum() / w.sum())                 # the catalogue's X-ray shares with their scatter, mean set to the truth inside
        prof = None
        for t, si, so in TRUTHS if planted else TRUTHS[:1]:
            d["y"] = q["noise"][k][:, 0] + (si * q["inside"][k][:, 0] + so * q["outside"][k][:, 0] if planted else 0.)
            r = analyse(d, A, nboot=400, seed=50 + i, full=True, prof=prof)
            prof = r["_"]["prof"]
            r.pop("_")
            out[nm + "_" + t] = {v: r[v] for v in ("s_in", "e_in", "s_out", "e_out", "s_far", "e_far", "X", "e_X", "S", "e_S", "sig_S", "R", "e_R", "chi2", "neff", "A", "e_A")}
    return out


def st_mocksum():
    fs = mock_files()
    res = pool_map(_mocksum_job, [(f, i) for i, f in enumerate(fs)], chunk=1)
    n = len(res)
    print("== KNOWN ANSWERS AND POWER: %d mocks, the clusters of the sample at random empty places of this map, gas planted before cut and filter ==" % n)
    out = dict(n=n)
    for nm in SAMPLES:
        for t, si, so in TRUTHS:
            v = {q: np.array([r[nm + "_" + t][q] for r in res]) for q in res[0][nm + "_" + t]}
            o = dict(med_in=np.median(v["s_in"]), med_out=np.median(v["s_out"]), med_far=np.median(v["s_far"]), mean_in=v["s_in"].mean(), mean_out=v["s_out"].mean(), mean_far=v["s_far"].mean(),
                     sd_in=v["s_in"].std(ddof=1), sd_out=v["s_out"].std(ddof=1), sd_far=v["s_far"].std(ddof=1), err_in=np.median(v["e_in"]), err_out=np.median(v["e_out"]), err_far=np.median(v["e_far"]),
                     sd_S=v["S"].std(ddof=1), err_S=np.median(v["e_S"]), sig_S=np.median(v["sig_S"]), sig_S_from_scatter=(so - 0.41) / v["S"].std(ddof=1), share_3sigma=(v["sig_S"] >= 3).mean(),
                     pull_out=((v["s_out"] - so) / v["e_out"]).std(ddof=1), chi2=np.median(v["chi2"]))
            o = {a: float(b) for a, b in o.items()}
            o["within_0p05"] = bool(abs(o["med_in"] - si) <= .05 and abs(o["med_out"] - so) <= .05)
            out[nm + "_" + t] = o
            print("  %-7s %-4s planted %.2f %.2f | median s_in %+.3f s_out %+.3f s_far %+.3f, within 0.05: %-5s | mean s_in %+.3f s_out %+.3f +- %.3f | scatter between mocks: s_in %.3f s_out %.3f s_far %.3f ; resampling error %.3f %.3f %.3f | S: median %+.1f sigma, scatter %.3f | chi2 %.1f"
                  % (nm, t, si, so, o["med_in"], o["med_out"], o["med_far"], o["within_0p05"], o["mean_in"], o["mean_out"], o["sd_out"] / n ** .5, o["sd_in"], o["sd_out"], o["sd_far"], o["err_in"], o["err_out"], o["err_far"], o["sig_S"], o["sd_S"], o["chi2"]))
    o = out["graded_A"]
    p1, p2 = o["sig_S"], o["sig_S_from_scatter"]
    print("POWER for the graded sample, truth 0.41 inside and 0.76 outside: S expected at %.1f sigma (median of the mocks, resampling error), %.1f sigma (from the scatter between mocks); %.0f %% of the mocks reach 3 sigma"
          % (p1, p2, 100 * o["share_3sigma"]))
    print("rule: NO POWER below 2.5 sigma -> %s" % ("NO POWER" if min(p1, p2) < 2.5 else "there is power"))
    save("mocks", out)


def st_null():
    """the map alone at random places: mean over the runs, scatter between runs against the resampling error, and the noise of one ring mean as a function of theta500"""
    c = sample()
    print("== EMPTY PLACES ==")
    for kind, txt, fs in (("empty", "empty places", mock_files() + mock_files("null_")), ("any", "any place", mock_files("any_"))):
        if not fs:
            continue
        res = pool_map(_mocksum_job, [(f, 200 + i, True) for i, f in enumerate(fs)], chunk=1)
        for nm in SAMPLES:
            v = np.array([[r[nm + "_null"][q] for q in ("s_in", "s_out", "s_far")] for r in res])
            e = np.array([[r[nm + "_null"][q] for q in ("e_in", "e_out", "e_far")] for r in res])
            n = len(v)
            sd = v.std(0, ddof=1)
            print("  %-12s %-7s %d runs: mean s_in %+.4f +- %.4f, s_out %+.3f +- %.3f, s_far %+.3f +- %.3f ; scatter between runs over resampling error: s_in %.4f / %.4f, s_out %.3f / %.3f ; runs beyond 3 of their own sigma: s_in %d, s_out %d"
                  % (txt, nm, n, v[:, 0].mean(), sd[0] / n ** .5, v[:, 1].mean(), sd[1] / n ** .5, v[:, 2].mean(), sd[2] / n ** .5, sd[0], np.sqrt((e[:, 0] ** 2).mean()), sd[1], np.sqrt((e[:, 1] ** 2).mean()),
                     (np.abs(v[:, 0] / e[:, 0]) > 3).sum(), (np.abs(v[:, 1] / e[:, 1]) > 3).sum()))
            save("null_%s_%s" % (kind, nm), dict(n=n, mean=v.mean(0).tolist(), err=(sd / n ** .5).tolist(), sd=sd.tolist(), resampling_error=np.sqrt((e ** 2).mean(0)).tolist()))
    # noise of one cluster's ring means against theta500
    fs = mock_files() + mock_files("null_")
    N = np.array([np.load(f)["noise"][:, 0] for f in fs])                                   # run, cluster, ring
    lt = np.log(c["th"])
    lv = np.log((N ** 2).mean(0))                                                            # mean square over the runs
    D = np.column_stack([np.ones(len(lt)), lt, lt ** 2])
    co = np.linalg.lstsq(D, lv, rcond=None)[0]
    sd = np.exp(0.5 * mm(D, co))
    f = np.sqrt((N ** 2).mean((0, 1)) / (sd ** 2).mean(0))                                    # mean of the log against the log of the mean
    np.savez(tmp("ringnoise.npz"), sd=sd * f, co=co, f=f)
    print("  noise of the ring means of one cluster (map units), theta500 3, 5, 10, 20 arcmin:")
    for t in (3., 5., 10., 20.):
        q = np.exp(0.5 * mm(np.array([1, np.log(t), np.log(t) ** 2]), co)) * f
        print("    %4.0f: %s" % (t, " ".join("%.2f" % x for x in q)))


# ================================================================ the clusters. tag "real": the catalogue's places on the released map; tag "rehearsal": random empty places on the map with planted gas
MASSF = {"m075": 0.75, "m110": 1.10}


def st_rehearsal_map():
    """gas planted into the released map before the filter, all clusters at once: graded 0.41 / 0.76, heavy 0.57 / 0.57"""
    import pickle
    c = sample()
    pos = places(c, 777)
    br = pickle.load(open(tmp("brute.pkl"), "rb"))
    v = np.array(np.load(tmp("raw.npy")))
    hv = in_bin(c, "heavy")
    for i in range(len(pos)):
        l, a, o = br[i]
        si, so = (.57, .57) if hv[i] else (.41, .76)
        plant(v, pos[i][0], pos[i][1], l, si * a + so * o)
    np.save(tmp("rehearsal_raw.npy"), v)
    np.save(tmp("rehearsal_pos.npy"), pos)
    for nm, band, hole in (("base", "base", True), ("high", "high", True), ("base_left", "base", False)):
        filter_file(tmp("rehearsal_raw.npy"), tmp("rehearsal_filt_%s.npy" % nm), FILT[band], hole)
    print("rehearsal map written")


def tag_info(tag):
    c = sample()
    if tag == "real":
        return c, "", np.column_stack([c["ra"], c["dec"]])
    pos = np.load(tmp("rehearsal_pos.npy"))
    return c, "rehearsal_", pos


def _inner_job(a):
    """the part of the ring means that comes from pixels inside R500: map cut to r < R500, then filtered"""
    fn, ra0, dec0, th = a
    R = rows()
    m = mem(fn)
    k1, k2 = R.rows_of(dec0 - RMAX * th / 60 - .01, dec0 + RMAX * th / 60 + .01)
    o = int(R.off[k1])
    v = np.zeros(int(R.off[k2]) - o, np.float32)
    idx, r, _, _, _ = disc(ra0, dec0, th)
    q = idx >= 0
    fl = flags_at(idx)
    q &= (fl & 4) == 0
    v[idx[q] - o] = m[idx[q]]
    out = np.zeros(len(v), np.float32)
    H = FILT["base"]
    for k in range(k1, k2):
        a1, b1 = int(R.off[k]) - o, int(R.off[k + 1]) - o
        if not v[a1:b1].any():
            continue
        n = int(R.n[k])
        x = np.zeros(n)
        j = (R.j0[k] + np.arange(R.nj[k])) % n
        x[j] = v[a1:b1]
        out[a1:b1] = sfft.irfft(sfft.rfft(x) * hm(n, H), n)[j]
    idx, r, dx, dy, _ = disc(ra0, dec0, RMAX * th)
    g = is_good(flags_at(idx))
    j = np.searchsorted(EDG, r[g] / th, side="right") - 1
    return np.bincount(j, out[idx[g] - o], minlength=NA)[:NA] / np.bincount(j, minlength=NA)[:NA]


def st_resp(tag, what="base"):
    """responses of the rings at the clusters' places; no map value is read"""
    c, pre, pos = tag_info(tag)
    kw = dict(halves=True) if what == "base" else dict(band="high") if what == "high" else {}
    f = MASSF.get(what, 1.) ** (1 / 3.)
    A = np.array(pool_map(_resp_job, [(p[0], p[1], t * f, kw) for p, t in zip(pos, c["th"])]), np.float32)
    np.save(tmp("%s_A_%s.npy" % (tag, what)), A)
    print("%s: responses (%s) of %d clusters" % (tag, what, len(A)))


def st_read(tag):
    """the ring means at the clusters' places"""
    c, pre, pos = tag_info(tag)
    out = dict(pos=pos)
    fl = tuple(pre + "filt_%s.npy" % q for q in ("base", "high", "base_left"))
    q = pool_map(_ring_job, [(p[0], p[1], t, dict(files=fl)) for p, t in zip(pos, c["th"])], chunk=8)
    for i, nm in enumerate(("base", "high", "left")):
        out["y_" + nm] = np.array([r[i][0] for r in q])
        out["rms_" + nm] = np.array([r[i][1] for r in q])
    for nm, f in MASSF.items():
        q = pool_map(_ring_job, [(p[0], p[1], t * f ** (1 / 3.), dict(files=fl[:1])) for p, t in zip(pos, c["th"])], chunk=8)
        out["y_" + nm], out["rms_" + nm] = np.array([r[0][0] for r in q]), np.array([r[0][1] for r in q])
    out["y_inner"] = np.array(pool_map(_inner_job, [("raw.npy" if tag == "real" else "rehearsal_raw.npy", p[0], p[1], t) for p, t in zip(pos, c["th"])], chunk=8))
    np.savez(tmp("%s_rings.npz" % tag), **out)
    print("%s: ring means of %d clusters read" % (tag, len(pos)))


def table(tag, nm, y="base", A=None, col=0):
    """table of one sample with its ring means and responses; col 0 all, 1 north-south, 2 east-west"""
    c = sample()
    c["X"] = xray_share(c)
    q = np.load(tmp("%s_rings.npz" % tag))
    k = in_bin(c, nm) if nm != "south" else in_bin(c, "graded") & (c["dec"] < -61)
    d = sub(c, k)
    d["y"], d["rms"] = q["y_" + y][k][:, col], q["rms_" + y][k]
    d["num"] = np.where(k)[0]
    A = np.load(tmp("%s_A_%s.npy" % (tag, y if A is None else A)), mmap_mode="r")
    return d, np.array(A[k][:, NA * col:NA * (col + 1)], float)


def strip(r):
    return {k: v for k, v in r.items() if k != "_"}


def verdict(g, h):
    q = rr(g, h)
    return word_of(g["S"], g["e_S"], q["sig_RR"], g["s_out"], g["e_out"]), q


def st_base(tag):
    print("== %s: THE STACKS, rules as written ==" % tag.upper())
    out = {}
    res = {}
    for nm in SAMPLES + ("south",):
        d, A = table(tag, nm)
        r = analyse(d, A, full=True)
        res[nm] = r
        g = r["_"]
        e = np.sqrt(np.diag(g["C"]))
        print(line(nm, r))
        print("     shells %s ; neighbours %+.2e +- %.1e ; correlation in-out %+.2f out-far %+.2f" % (" ".join("%.2f+-%.2f" % v for v in zip(r["shells"], r["e_shells"])), r["A"], r["e_A"], r["corr_in_out"], r["corr_out_far"]))
        print("     ring  " + " ".join("%7.2f" % x for x in XM))
        print("     Y     " + " ".join("%7.4f" % x for x in g["Ym"]))
        print("     error " + " ".join("%7.4f" % x for x in e))
        print("     model " + " ".join("%7.4f" % x for x in g["model"]))
        out[nm] = strip(r)
        out[nm].update(Y=g["Ym"].tolist(), err=e.tolist(), model=g["model"].tolist())
    w, q = verdict(res["graded"], res["heavy"])
    print("RR (graded over heavy) %.2f +- %.2f, above 1 by %.1f sigma, %.1f %% of the resamplings below 1" % (q["RR"], q["e_RR"], q["sig_RR"], 100 * q["below1"]))
    print("WORD by the frozen rule, base case: %s" % w)
    out["RR"], out["word"] = q, w
    save(tag + "_base", out)


def ring_sigma(d):
    """noise of every ring mean of every cluster, from the empty places, scaled with the cluster's own pixel scatter"""
    q = np.load(tmp("ringnoise.npz"))
    lt = np.log(d["th"])
    s = np.exp(0.5 * mm(np.column_stack([np.ones(len(lt)), lt, lt ** 2]), q["co"])) * q["f"]
    return s * (d["rms"] / np.median(d["rms"]))[:, None]


def outliers(d, r, cut=5., noise_only=False):
    """clusters with any ring more than `cut` sigma from the fitted stack; sigma = the sample's own robust scatter of (y - model) over noise in that ring, at least 1"""
    m = np.einsum("ikr,k->ir", r["_"]["T"], r["_"]["p"]) * yunit(d["M"], d["z"])[:, None]
    t = (d["y"] - m) / ring_sigma(d)
    s = np.ones(NA) if noise_only else np.maximum(1.4826 * np.median(np.abs(t - np.median(t, 0)), 0), 1.)
    return (np.abs(t) / s > cut).any(1)


def raisers(d, A, r, n=5):
    """the n clusters whose removal lowers S most (covariance and templates kept)"""
    g = r["_"]
    w, T = g["w"], g["T"]
    Y = d["y"] / yunit(d["M"], d["z"])[:, None]
    Ci = g["Ci"]
    s = np.zeros(len(w))
    for i in range(len(w)):
        k = np.arange(len(w)) != i
        p = gls((np.tensordot(w[k], T[k], (0, 0)) / w[k].sum()).T, mm(w[k], Y[k]) / w[k].sum(), Ci)[0]
        s[i] = share_between(p, r["c500"], SHELLS, 1, 2) - (w[k] * d["X"][k]).sum() / w[k].sum()
    return np.argsort(s)[:n], s


GASP = 1.2                              # d ln Mgas / d ln r at R500, to move the X-ray gas mass to another R500


def st_vary(tag):
    print("== %s: THE VARIATIONS ==" % tag.upper())
    T = {nm: table(tag, nm) for nm in ("graded", "heavy")}
    base = {nm: analyse(*T[nm], full=True) for nm in T}
    rows_ = []

    def show(name, g, h, counts=True):
        w, q = verdict(g, h)
        rows_.append(dict(name=name, word=w, counts=counts, n=g["n"], nh=h["n"], s_in=g["s_in"], s_out=g["s_out"], e_out=g["e_out"], X=g["X"], S=g["S"], e_S=g["e_S"], sig_S=g["sig_S"], R=g["R"], Rh=h["R"],
                          s_out_h=h["s_out"], X_h=h["X"], RR=q["RR"], e_RR=q["e_RR"], sig_RR=q["sig_RR"], below1=q["below1"], chi2=g["chi2"], dof=g["dof"], chi2_h=h["chi2"], S_h=h["S"], sig_S_h=h["sig_S"]))
        print("  %-44s n %3d %3d | s_in %.3f s_out %.3f +- %.3f X %.3f | S %+.3f = %+.1f sigma | heavy s_out %.3f X %.3f | RR %.2f +- %.2f = %+.1f sigma (%.1f %% below 1) | chi2 %.1f/%d %.1f | %s%s"
              % (name, g["n"], h["n"], g["s_in"], g["s_out"], g["e_out"], g["X"], g["S"], g["sig_S"], h["s_out"], h["X"], q["RR"], q["e_RR"], q["sig_RR"], 100 * q["below1"], g["chi2"], g["dof"], h["chi2"], w, "" if counts else "   (information, not in the list)"), flush=True)

    both = lambda **kw: [analyse(*T[nm], full=True, **kw) for nm in ("graded", "heavy")]
    pick = lambda nm, k: (sub(T[nm][0], k), T[nm][1][k])
    show("as written", base["graded"], base["heavy"])
    show("no gas share below zero", *both(nonneg=True))
    show("rings inside 0.5 R500 left out", *both(use=XM > 0.5))
    H = [table(tag, nm, "high") for nm in ("graded", "heavy")]
    show("own filter m 300 to 360", *[analyse(*q, full=True) for q in H])
    show("concentration x 0.7", *both(cfac=0.7))
    show("concentration x 1.4", *both(cfac=1.4))
    for key, f in MASSF.items():
        q = [table(tag, nm, key) for nm in ("graded", "heavy")]
        for d, _ in q:
            d["M"], d["th"] = d["M"] * f, d["th"] * f ** (1 / 3.)
            d["X"] = d["X"] * f ** (GASP / 3 - 1)
        m = [analyse(*u, full=True) for u in q]
        show("true mass %.2f of the catalogue's" % f, *m)
        show("   the same, only the graded clusters", m[0], base["heavy"], False)
        for d, _ in q:
            d["X"] = d["X"] * f ** (-GASP / 3)
        show("   the same, X-ray gas mass not moved to new R500", *[analyse(*u, full=True) for u in q], False)
    show("turbulence bracket (Nelson et al. 2014)", *both(bracket=True))
    show("neighbours' term all the way in", *both(xcut=0.))
    show("last shell 2 to 6", *both(shells=np.array([0, .3, 1, 2, 6.])))
    show("equal weights", *both(equal=True))
    show("CTS500 > 50", *[analyse(*pick(nm, T[nm][0]["cts"] > 50), full=True) for nm in T])
    show("PCONT < 0.02", *[analyse(*pick(nm, T[nm][0]["pcont"] < 0.02), full=True) for nm in T])
    top, _ = raisers(*T["graded"], base["graded"])
    k = np.ones(len(T["graded"][0]["M"]), bool)
    k[top] = False
    show("without the 5 that raise S most", analyse(*pick("graded", k), full=True), base["heavy"])
    dd = T["graded"][0]
    print("       left out: " + "; ".join("RA %.2f Dec %.2f M %.2e z %.3f th %.1f w %.1f %%" % (dd["ra"][i] % 360, dd["dec"][i], dd["M"][i], dd["z"][i], dd["th"][i], 100 * base["graded"]["_"]["w"][i] / base["graded"]["_"]["w"].sum()) for i in top))
    o = {nm: outliers(T[nm][0], base[nm]) for nm in T}
    show("more than 5 sigma off removed", *[analyse(*pick(nm, ~o[nm]), full=True) for nm in T])
    # information
    o = {nm: outliers(T[nm][0], base[nm], noise_only=True) for nm in T}
    show("more than 5 sigma of the noise off removed", *[analyse(*pick(nm, ~o[nm]), full=True) for nm in T], False)
    show("covariance of the stacks, kept fixed (simple way)", *both(cov="simple"), False)
    show("diagonal covariance", *both(cov="diagonal"), False)
    show("no neighbours' term", *both(neigh=False), False)
    show("neighbours: one pressure for all clusters", *both(phys_neigh=True), False)
    show("beam without pixel window (1.40)", *both(beam=1.4), False)
    show("X-ray share as ratio of sums", *both(xratio=True), False)
    L = [table(tag, nm, "left", "base") for nm in ("graded", "heavy")]
    show("replaced pixels left as released, not zeroed", *[analyse(*q, full=True) for q in L], False)
    save(tag + "_vary", rows_)
    words = [r["word"] for r in rows_ if r["counts"]]
    print("words over the list: " + ", ".join("%s %d" % (w, words.count(w)) for w in sorted(set(words))) + " -> %s%s" % (words[0], " [FRAGILE]" if len(set(words)) > 1 else ""))


def st_checks(tag):
    print("== %s: HALVES OF THE RINGS, MUTATION, PRINTED NUMBERS ==" % tag.upper())
    out = {}
    for nm in SAMPLES:
        r = []
        for col in (1, 2):
            d, A = table(tag, nm, col=col)
            r.append(analyse(d, A, full=True))
        df = r[0]["_"]["so"] - r[1]["_"]["so"]
        v = (r[0]["s_out"] - r[1]["s_out"]) / df.std(ddof=1)
        di = r[0]["_"]["si"] - r[1]["_"]["si"]
        print("  %-7s north-south: s_in %.3f s_out %.3f +- %.3f S %+.1f sigma chi2 %.1f | east-west: s_in %.3f s_out %.3f +- %.3f S %+.1f sigma chi2 %.1f | difference s_out %+.3f +- %.3f = %+.1f sigma, s_in %+.1f sigma"
              % (nm, r[0]["s_in"], r[0]["s_out"], r[0]["e_out"], r[0]["sig_S"], r[0]["chi2"], r[1]["s_in"], r[1]["s_out"], r[1]["e_out"], r[1]["sig_S"], r[1]["chi2"], r[0]["s_out"] - r[1]["s_out"], df.std(ddof=1), v, (r[0]["s_in"] - r[1]["s_in"]) / di.std(ddof=1)))
        print("          Y  N-S " + " ".join("%7.4f" % x for x in r[0]["_"]["Ym"]))
        print("          model   " + " ".join("%7.4f" % x for x in r[0]["_"]["model"]))
        print("          Y  E-W " + " ".join("%7.4f" % x for x in r[1]["_"]["Ym"]))
        print("          model   " + " ".join("%7.4f" % x for x in r[1]["_"]["model"]))
        out["halves_" + nm] = dict(NS=strip(r[0]), EW=strip(r[1]), diff=float(r[0]["s_out"] - r[1]["s_out"]), sigma=float(v))
    # y beyond R500 halved
    q = np.load(tmp("%s_rings.npz" % tag))
    for txt in ("map values beyond R500 halved before the filter", "ring means beyond R500 halved after the filter"):
        r = []
        for nm in ("graded", "heavy"):
            d, A = table(tag, nm)
            if txt.startswith("map"):
                d["y"] = 0.5 * d["y"] + 0.5 * q["y_inner"][d["num"]]
            else:
                d["y"] = np.where(XM > 1, 0.5, 1.) * d["y"]
            r.append(analyse(d, A, full=True))
        w, v = verdict(*r)
        print("  %s: graded s_in %.3f s_out %.3f +- %.3f, S %+.1f sigma, RR %.2f = %+.1f sigma, chi2 %.1f -> %s" % (txt, r[0]["s_in"], r[0]["s_out"], r[0]["e_out"], r[0]["sig_S"], v["RR"], v["sig_RR"], r[0]["chi2"], w))
        out[txt] = dict(s_out=r[0]["s_out"], S=r[0]["S"], sig_S=r[0]["sig_S"], RR=v["RR"], sig_RR=v["sig_RR"], word=w)
    # printed, no word
    r = {nm: analyse(*table(tag, nm), full=True) for nm in SAMPLES + ("south",)}
    for nm in ("graded", "light", "medium", "heavy", "south"):
        s = r[nm]
        t = np.hypot(s["e_out"], 0.24 * s["s_out"])
        star = {"light": .57, "medium": .32, "heavy": .22}.get(nm, .43)
        cc = s["c500"]
        m2 = float(mfun(2., cc))
        g = r[nm]["_"]
        b2 = lambda si, so, X: (si + star * X + (so + .012 / FB) * (m2 - 1)) / m2
        v, e = b2(s["s_in"], s["s_out"], s["X"]), float(np.std(b2(g["si"], g["so"], g["X"]), ddof=1))
        print("  %-7s s_out against 0.3: %+.1f sigma ; against 0.92 with the mass-scale error: %+.1f sigma ; against 0.76: %+.1f sigma ; baryons inside 2 R500 over a full share %.2f +- %.2f (with 24 %%: +- %.2f), %.1f sigma below 1 ; weighed over X-ray gas inside R500 %.2f +- %.2f"
              % (nm, (s["s_out"] - .3) / s["e_out"], (s["s_out"] - .92) / t, (s["s_out"] - .76) / s["e_out"], v, e, np.hypot(e, .24 * v), (1 - v) / np.hypot(e, .24 * v), s["s_in"] / s["X"], np.std(g["si"] / g["X"], ddof=1)))
        out["printed_" + nm] = dict(vs03=(s["s_out"] - .3) / s["e_out"], vs092=(s["s_out"] - .92) / t, baryons2=v, e_baryons2=e, q=s["s_in"] / s["X"])
    q = lambda a, b: (a["s_in"] / a["X"]) / (b["s_in"] / b["X"])
    b = (r["light"]["_"]["si"] / r["light"]["_"]["X"]) / (r["heavy"]["_"]["si"] / r["heavy"]["_"]["X"])
    print("  weighed over X-ray gas inside R500, light over heavy: %.2f +- %.2f (explanation C needs 1.38)" % (q(r["light"], r["heavy"]), b.std(ddof=1)))
    out["Q_light_heavy"] = [float(q(r["light"], r["heavy"])), float(b.std(ddof=1))]
    save(tag + "_checks", json.loads(json.dumps(out, default=float)))


def _shift_job(a):
    seed, ra, dec, th = a
    rng = np.random.default_rng(seed)
    for _ in range(4000):
        t, p = rng.uniform(1, 3), rng.uniform(0, 2 * np.pi)
        d2 = dec + t * np.cos(p)
        r2 = ra + t * np.sin(p) / np.cos(np.radians(d2))
        if 305 < r2 < 415 and -71 < d2 < -41.5 and 1 <= sep_deg(r2, d2, ra, dec) <= 3 and coverage((r2, d2, th)).min() >= 0.9:
            return r2, d2
    return np.nan, np.nan


def st_shift(tag, n="1"):
    """the clusters moved by 1 to 3 degrees in a random direction"""
    c, pre, pos = tag_info(tag)
    print("== %s: CLUSTERS MOVED BY 1 TO 3 DEGREES ==" % tag.upper())
    out = []
    for s in range(int(n)):
        p2 = np.array(pool_map(_shift_job, [((31 + s, i), p[0], p[1], t) for i, (p, t) in enumerate(zip(pos, c["th"]))], chunk=8))
        ok = np.isfinite(p2[:, 0])
        A = np.array(pool_map(_resp_job, [(p[0], p[1], t, {}) for p, t in zip(p2[ok], c["th"][ok])]), float)
        q = pool_map(_ring_job, [(p[0], p[1], t, dict(files=(pre + "filt_base.npy",))) for p, t in zip(p2[ok], c["th"][ok])], chunk=8)
        cc = sub(c, ok)
        cc["X"] = xray_share(cc)
        cc["y"], cc["rms"] = np.array([r[0][0][0] for r in q]), np.array([r[0][1] for r in q])
        o = {}
        for nm in SAMPLES:
            k = in_bin(cc, nm)
            r = analyse(sub(cc, k), A[k])
            print("  shift %d %-7s n %3d s_in %+.3f +- %.3f (%+.1f sigma) s_out %+.3f +- %.3f (%+.1f sigma) chi2 %.1f" % (s, nm, r["n"], r["s_in"], r["e_in"], r["s_in"] / r["e_in"], r["s_out"], r["e_out"], r["s_out"] / r["e_out"], r["chi2"]))
            o[nm] = strip(r)
        out.append(o)
    save(tag + "_shift", out)



# ================================================================ check 4: the heavy clusters on the ACT map (0.5 arcmin rows of constant declination), through the same filter
ACT_BEAM = 1.6


def act_piece():
    """y (units of 1e-6) between Dec -62 and -40, RA 295 to 430, filtered over whole rows of 43,200 pixels; and which pixels lie more than 90 arcmin from a blank area"""
    from scipy.ndimage import distance_transform_edt
    fn = tmp("act_piece.npz")
    if os.path.exists(fn):
        q = np.load(fn)
        return q["y"], q["good"], q["dec"], q["ra"]
    m = np.memmap(os.path.join(EXT, "act_dr6_nilc", "south_ComptonY.f32be"), dtype=">f4", mode="r", shape=(3239, 43200))
    r1, r2, c1, c2 = 120, 2760, 13200, 29400
    a = np.array(m[r1:r2, c1:c2], np.float32)
    dec = (np.arange(r1, r2) - 7559.5) / 120.
    ra = (21600 - np.arange(c1, c2)) / 120. + 360
    cell = a.reshape((r2 - r1) // 10, 10, (c2 - c1) // 10, 10)
    blank = (cell.std((1, 3)) < 2e-8) | ~np.isfinite(cell).all((1, 3))
    dist = distance_transform_edt(~blank, sampling=(5., 5. * np.cos(np.radians(51.))))
    good = np.repeat(np.repeat(dist > 90, 10, 0), 10, 1)
    a = np.nan_to_num(a) * 1e6
    H = hm(43200, FILT["base"])
    out = np.zeros_like(a)
    for i in range(0, len(a), 40):
        x = np.zeros((min(40, len(a) - i), 43200))
        x[:, c1:c2] = a[i:i + 40]
        out[i:i + 40] = sfft.irfft(sfft.rfft(x, axis=1) * H, 43200, axis=1)[:, c1:c2]
    np.savez(fn, y=out, good=good, dec=dec, ra=ra)
    return out, good, dec, ra


def act_rings(y, good, dec, ra, ra0, dec0, th):
    rad = RMAX * th
    i1, i2 = np.searchsorted(dec, [dec0 - rad / 60 - .02, dec0 + rad / 60 + .02])
    hw = np.degrees(np.arcsin(min(1., np.sin(np.radians(rad / 60)) / np.cos(np.radians(abs(dec0) + rad / 60))))) + .02
    j1, j2 = np.searchsorted(-ra, [-(ra0 + hw), -(ra0 - hw)])
    r = 60 * sep_deg(ra[j1:j2][None, :], dec[i1:i2][:, None], ra0, dec0)
    k = r < rad
    j = np.searchsorted(EDG, r[k] / th, side="right") - 1
    g = good[i1:i2, j1:j2][k]
    na, ng = np.bincount(j, minlength=NA)[:NA], np.bincount(j[g], minlength=NA)[:NA]
    if dec0 - rad / 60 < dec[0] or dec0 + rad / 60 > dec[-1] or (ng < 0.9 * na).any():
        return None
    v = y[i1:i2, j1:j2][k][g]
    return np.bincount(j[g], v, minlength=NA)[:NA] / ng


def _clean_job(a):
    return response(*a, clean=True).astype(np.float32)


def st_act():
    print("== CHECK 4: THE HEAVY CLUSTERS ON THE ACT MAP, SAME FILTER ==")
    y, good, dec, ra = act_piece()
    out = {}
    for nm in ("heavy", "graded"):
        d, A = table("real", nm)
        R = [act_rings(y, good, dec, ra, d["ra"][i], d["dec"][i], d["th"][i]) for i in range(len(d["M"]))]
        k = np.array([q is not None for q in R])
        a = np.array([q for q in R if q is not None])
        d = sub(d, k)
        A = A[k]
        w = weights(d["M"], d["z"], d["th"], d["rms"])
        yu = yunit(d["M"], d["z"])
        n = len(w)
        r = analyse(d, A, full=True)
        g = r["_"]
        # model of the same stack at the beam and the uncut rings of ACT, with the shares fitted on SPT
        Ac = np.array(pool_map(_clean_job, list(zip(d["ra"], d["dec"], d["th"]))), float)
        Mm, zm = r["M"], r["z"]
        P = profiles(r["c500"], r500_mpc(Mm, zm), zm, beam=ACT_BEAM)
        Ta = np.einsum("irb,ikb->ikr", Ac, at_theta(P, d["th"]), optimize=True)
        ms = np.einsum("ikr,k->ir", g["T"], g["p"])
        ma = np.einsum("ikr,k->ir", Ta, g["p"])
        S_, A_ = d["y"] / yu[:, None], a / yu[:, None]
        rng = np.random.default_rng(6)
        W = np.array([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(1000)], float) * w
        W = np.vstack([w, W])
        f = lambda q: mm(W, q) / W.sum(1)[:, None]
        s, t, u, v = f(S_), f(A_), f(ms), f(ma)
        # ACT brought to the beam of SPT with the ratio of the models: additive, because the rings pass through zero
        t2 = t + (u - v)
        df = t2 - s
        e = df[1:].std(0, ddof=1)
        ins = XM < 2
        print("  %s: %d clusters on both maps" % (nm, n))
        print("     ring             " + " ".join("%7.2f" % q for q in XM))
        print("     SPT              " + " ".join("%7.4f" % q for q in s[0]))
        print("     ACT, SPT's beam  " + " ".join("%7.4f" % q for q in t2[0]))
        print("     difference/error " + " ".join("%7.1f" % q for q in df[0] / e))
        # one number: amplitude of the ACT rings inside 2 R500 on the SPT rings, errors from the differences
        C = np.cov(df[1:][:, ins].T)
        Ci = np.linalg.inv(C)
        amp = np.array([mm(mm(s[i][ins], Ci), t2[i][ins]) / mm(mm(s[i][ins], Ci), s[i][ins]) for i in range(len(W))])
        first = t2[:, :4].sum(1) / s[:, :4].sum(1)
        print("     ACT over SPT, one factor for the rings inside 2 R500: %.3f +- %.3f ; first four rings summed: %.3f +- %.3f" % (amp[0], amp[1:].std(ddof=1), first[0], first[1:].std(ddof=1)))
        out[nm] = dict(n=n, spt=s[0].tolist(), act=t2[0].tolist(), err=e.tolist(), factor=[float(amp[0]), float(amp[1:].std(ddof=1))], first4=[float(first[0]), float(first[1:].std(ddof=1))])
    save("act", out)



# ================================================================ information, thought of only after the clusters had been read; moves no word
def act_rings_halves(y, good, dec, ra, ra0, dec0, th):
    """as act_rings, for all pixels, the north-south half and the east-west half"""
    rad = RMAX * th
    if dec0 - rad / 60 < dec[0] or dec0 + rad / 60 > dec[-1]:
        return None
    i1, i2 = np.searchsorted(dec, [dec0 - rad / 60 - .02, dec0 + rad / 60 + .02])
    hw = np.degrees(np.arcsin(min(1., np.sin(np.radians(rad / 60)) / np.cos(np.radians(abs(dec0) + rad / 60))))) + .02
    j1, j2 = np.searchsorted(-ra, [-(ra0 + hw), -(ra0 - hw)])
    r = 60 * sep_deg(ra[j1:j2][None, :], dec[i1:i2][:, None], ra0, dec0)
    dy, dx = (dec[i1:i2][:, None] - dec0) * np.ones(j2 - j1), (ra[j1:j2] - ra0)[None, :] * np.cos(np.radians(dec[i1:i2]))[:, None]
    k = r < rad
    j = np.searchsorted(EDG, r[k] / th, side="right") - 1
    g, v, ns = good[i1:i2, j1:j2][k], y[i1:i2, j1:j2][k], (np.abs(dy) >= np.abs(dx))[k]
    if (np.bincount(j[g], minlength=NA)[:NA] < 0.9 * np.bincount(j, minlength=NA)[:NA]).any():
        return None
    return np.array([np.bincount(j[q], v[q], minlength=NA)[:NA] / np.bincount(j[q], minlength=NA)[:NA] for q in (g, g & ns, g & ~ns)])


def _clean_halves_job(a):
    return response(*a, halves=True, clean=True).astype(np.float32)


def _null_halves_job(a):
    i, f = a
    c = sample()
    c["X"] = xray_share(c)
    A = np.load(tmp("real_A_base.npy"), mmap_mode="r")                          # the responses at the clusters' own places stand in for those at the random places
    q = np.load(f)
    o = {}
    for nm in SAMPLES:
        k = in_bin(c, nm)
        r = []
        for col in (1, 2):
            d = sub(c, k)
            d["y"], d["rms"] = q["noise"][k][:, col], q["rms"][k]
            r.append(analyse(d, np.array(A[k][:, NA * col:NA * (col + 1)], float), nboot=300, seed=i, full=True))
        o[nm] = (r[0]["s_out"], r[1]["s_out"], float((r[0]["_"]["so"] - r[1]["_"]["so"]).std(ddof=1)))
    return o


WORDTRUTHS = ((.41, .76), (.41, .41), (.41, .30), (.28, .76), (.28, .55))


def _words_job(a):
    """the word of the frozen rule for known shares of the graded clusters, heavy ones 0.57 inside and outside, X-ray shares 0.42 and 0.58"""
    i, f = a
    c = sample()
    c["X"] = xray_share(c)
    q = np.load(f)

    def one(nm, si, so, x):
        k = in_bin(c, nm)
        d = sub(c, k)
        d["y"], d["rms"] = (q["noise"] + si * q["inside"] + so * q["outside"])[k][:, 0], q["rms"][k]
        w = weights(d["M"], d["z"], d["th"], d["rms"])
        d["X"] = d["X"] * x * w.sum() / (w * d["X"]).sum()
        return analyse(d, np.array(q["A"][k], float), nboot=500, seed=i, full=True)
    h = one("heavy", .57, .57, .58)
    o = []
    for si, so in WORDTRUTHS:
        g = one("graded", si, so, .42)
        w, v = verdict(g, h)
        o.append((w, g["sig_S"], v["sig_RR"], g["s_out"], g["e_out"]))
    return o


def st_extra():
    print("== INFORMATION ADDED AFTER THE CLUSTERS HAD BEEN READ (moves no word) ==")
    out = {}
    R = {}
    print("  the gas weighed inside R500 on this map as the reference instead of the X-ray gas:")
    for nm in SAMPLES + ("south",):
        d, A = table("real", nm)
        r = analyse(d, A, full=True)
        R[nm] = (d, r)
        g = r["_"]
        v, e = r["s_out"] - r["s_in"], float((g["so"] - g["si"]).std(ddof=1))
        q, eq = r["s_out"] / r["s_in"], float((g["so"] / g["si"]).std(ddof=1))
        out["own_" + nm] = dict(diff=v, err=e, ratio=q, e_ratio=eq)
        print("    %-7s s_in %.3f, s_out %.3f: s_out - s_in %+.3f +- %.3f = %+.1f sigma ; s_out / s_in %.2f +- %.2f ; s_in / X %.2f +- %.2f" % (nm, r["s_in"], r["s_out"], v, e, v / e, q, eq, r["s_in"] / r["X"], float((g["si"] / g["X"]).std(ddof=1))))
    a, h = R["graded"][1], R["heavy"][1]
    q = (a["_"]["so"] / a["_"]["si"]) / (h["_"]["so"] / h["_"]["si"])
    v = (a["s_out"] / a["s_in"]) / (h["s_out"] / h["s_in"])
    print("    graded over heavy of s_out / s_in: %.2f +- %.2f, above 1 by %.1f sigma, %.1f %% of the resamplings below 1" % (v, q.std(ddof=1), (v - 1) / q.std(ddof=1), 100 * (q < 1).mean()))
    out["own_RR"] = dict(RR=float(v), e_RR=float(q.std(ddof=1)), below1=float((q < 1).mean()))
    print("  error of s_out from resampling patches of sky instead of clusters (covariance of the fit kept):")
    for nm in SAMPLES:
        d, r = R[nm]
        g = r["_"]
        w, T, n = g["w"], g["T"], len(g["w"])
        Y, Tf, nk = d["y"] / yunit(d["M"], d["z"])[:, None], T.reshape(n, -1), T.shape[1]
        rng = np.random.default_rng(3)
        t = []
        for dra, dde in ((0, 0), (4, 3), (6, 5), (10, 8)):
            p = np.arange(n) if not dra else np.floor((d["ra"] - 300) / dra) * 100 + np.floor((d["dec"] + 72) / dde)
            u, inv = np.unique(p, return_inverse=True)
            s = []
            for _ in range(1000):
                m = w * np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[inv]
                s.append(share_between(gls((mm(m, Tf) / m.sum()).reshape(nk, -1).T, mm(m, Y) / m.sum(), g["Ci"])[0], r["c500"], SHELLS, 1, 2))
            t.append(("%d patches of %d x %d deg" % (len(u), dra, dde) if dra else "%d clusters" % n, float(np.std(s, ddof=1))))
        out["patches_" + nm] = t
        print("    %-7s %s" % (nm, " ; ".join("%s %.3f" % q for q in t)))
    print("  north-south minus east-west in empty places:")
    fs = mock_files() + mock_files("null_")
    res = pool_map(_null_halves_job, list(enumerate(fs)), chunk=1)
    for nm in SAMPLES:
        v = np.array([r[nm] for r in res])
        t = (v[:, 0] - v[:, 1]) / v[:, 2]
        out["null_halves_" + nm] = [len(v), float((v[:, 0] - v[:, 1]).mean()), float((v[:, 0] - v[:, 1]).std(ddof=1)), float(np.median(v[:, 2])), float(t.std(ddof=1)), int((np.abs(t) > 3).sum())]
        print("    %-7s %d runs: difference of s_out %+.3f, scatter %.3f, resampling error %.3f ; largest %.1f of its own sigma" % (nm, len(v), out["null_halves_" + nm][1], out["null_halves_" + nm][2], out["null_halves_" + nm][3], np.abs(t).max()))
    print("  the word of the frozen rule for known shares, graded clusters planted at empty places, heavy ones at 0.57 / 0.57:")
    res = pool_map(_words_job, list(enumerate(mock_files())), chunk=1)
    for j, (si, so) in enumerate(WORDTRUTHS):
        w = [r[j][0] for r in res]
        m = [float(np.median([r[j][i] for r in res])) for i in (1, 2, 3, 4)]
        t = {u: w.count(u) for u in ("SHORT ONLY INSIDE", "UNDECIDED", "SHORT OUTSIDE TOO")}
        out["words_%.2f_%.2f" % (si, so)] = dict(t, median=m)
        print("    inside %.2f outside %.2f: %s ; median S %+.1f sigma, RR %+.1f sigma, s_out %.3f +- %.3f" % (si, so, ", ".join("%s %d" % u for u in t.items()), *m))
    print("  the clusters on both maps, by half, and the shares each map gives for them:")
    y, good, dec, ra = act_piece()
    for nm in ("heavy", "graded", "light"):
        d0, _ = table("real", nm)
        q = [act_rings_halves(y, good, dec, ra, *p) for p in zip(d0["ra"], d0["dec"], d0["th"])]
        k = np.array([u is not None for u in q])
        a = np.array([u for u in q if u is not None])
        Ac = np.array(pool_map(_clean_halves_job, list(zip(d0["ra"][k], d0["dec"][k], d0["th"][k]))), float)
        for col, t in ((0, "all"), (1, "north-south"), (2, "east-west")):
            d, A = table("real", nm, col=col)
            d = sub(d, k)
            r = analyse(d, A[k], full=True)
            da = dict(d)
            da["y"] = a[:, col]
            s = analyse(da, Ac[:, NA * col:NA * (col + 1)], full=True, beam=ACT_BEAM)
            print("    %-7s %-11s %3d clusters: this map s_in %.3f +- %.3f s_out %.3f +- %.3f ; ACT s_in %.3f +- %.3f s_out %.3f +- %.3f" % (nm, t, r["n"], r["s_in"], r["e_in"], r["s_out"], r["e_out"], s["s_in"], s["e_in"], s["s_out"], s["e_out"]))
            out["both_%s_%s" % (nm, t)] = dict(n=r["n"], spt=[r["s_in"], r["e_in"], r["s_out"], r["e_out"]], act=[s["s_in"], s["e_in"], s["s_out"], s["e_out"]])
    save("extra", json.loads(json.dumps(out, default=float)))


if __name__ == "__main__":
    t0 = time.time()
    globals()["st_" + sys.argv[1]](*sys.argv[2:])
    print("[%s: %.0f s]" % (" ".join(sys.argv[1:]), time.time() - t0), flush=True)
