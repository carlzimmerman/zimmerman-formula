#!/usr/bin/env python3
"""GOC1, blind second program for Part 1 (the weight of the outer gas).

Written from FROZEN_CRITERIA.md alone. The first program (goc1*.py, *.out, *.json, RESULT.md) was not opened.
Information only. kappa = 1/2, 5.41 and L* are FITTED; no number here uses a0.

Physics (own derivation)
  Balance: dP_gas/dr = -rho_gas G M(<r) / r^2.  Gas in shell k (a_k < x < b_k, x = r/R500) is a constant share s_k of
  0.156 times the total mass, so rho_gas = s_k 0.156 rho_tot.  With m(x) = M(<x R500)/M500 and rho_tot = M500 m'(x) / (4 pi R500^3 x^2):
      P_e(x)/P500 = C0 * sum_k s_k * integral over x' in shell k, x' > x, of m(x') m'(x') / x'^4 dx'
      C0 = (0.59/1.14) * 0.156 * G M500^2 / (4 pi R500^4) / P500     (the same number for every mass and redshift)
  Gas at radius x' presses with the same pressure on everything inside it, so on the sky it adds a chord of length 2 sqrt(x'^2 - b^2):
      Y(b) = y / (sigma_T/m_e c^2 P500 R500) = 2 C0 sum_k s_k integral_{x' > b, shell k} m m'/x'^4 sqrt(x'^2 - b^2) dx'

Good pixels (own choice, stage `mask`): the blank areas of the map are smooth (scatter 1e-11 to 1e-7), not zero, and the map
climbs from blank to full strength over about 90 arcmin (a taper multiplied into the map). A pixel counts as good only if it lies
more than 90 arcmin from the nearest blank area.

One fact was handed over by the coordinator half way (found on empty sky): the blank areas are not zero. It was checked here on
12,000 random places, and the cut for good pixels is my own.

Usage: blind.py STAGE [args].  Results are gathered in blind.json; the printed lines go to blind.out. Order from scratch:
  geometry ; mask ; physics ; mocks 0 12 ; mocks 12 24 ; mocks 0 12 0 ; mocks 12 24 0 ; mocksum ; real ; noise ;
  null 0 25 2 ; null 25 62 2 ; null 62 100 2 ; null 0 25 0 ; null 25 62 0 ; null 62 100 0 ; nullsum ; x_cut ; x_few ; x_shells ; word ;
  x_inner ; x_wedge ; x_scatter ; same
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys
import json
import time
import numpy as np
from multiprocessing import get_context
from scipy.special import i0e
from scipy.ndimage import uniform_filter
from scipy.spatial import cKDTree
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CAT = os.path.join(REPO, "_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits")
MAPS = os.path.abspath(os.path.join(REPO, "..", "_external_data/act_dr6_nilc"))
JS = os.path.join(HERE, "blind.json")
NW = 4

# ---------------------------------------------------------------- constants (SI)
G = 6.67430e-11
MSUN = 1.98847e30
MPC = 3.0856775814913673e22
KEV = 1.602176634e-16
SIGT = 6.6524587321e-29
MEC2 = 510.99895            # keV
H0 = 70.0
OM = 0.3
FB = 0.156
MU, MUE = 0.59, 1.14
BEAM = 1.6                  # arcmin, FWHM
F2S = 2.354820045
NROW, NCOL, NSOUTH = 8041, 43200, 3239
BLANK = 2e-8                # local scatter below this = blank area
FAR = 90.                   # arcmin a good pixel must keep from the nearest blank area

EDG = np.array([0, .25, .5, .75, 1, 1.25, 1.5, 1.85, 2.25, 2.75, 3.35, 4, 5, 6, 7, 8.])
NA = len(EDG) - 1
XM = 0.5 * (EDG[1:] + EDG[:-1])
SHELLS = np.array([0, .15, .3, 1, 2, 4.])
XCUT = 2.4                  # neighbours' term: nothing inside this
BINS = (("light", 0.5e14, 1.5e14), ("middle", 1.5e14, 2.5e14), ("heavy", 2.5e14, 1e18))


def E2(z):
    return OM * (1 + np.asarray(z, float)) ** 3 + 1 - OM


def da_mpc(z):
    """Angular diameter distance, flat LCDM, H0 = 70, Om = 0.3 (Gauss-Legendre)."""
    z = np.atleast_1d(np.asarray(z, float))
    u, w = np.polynomial.legendre.leggauss(32)
    zz = 0.5 * z[:, None] * (u + 1)
    return 299792.458 / H0 * (0.5 * z * (w / np.sqrt(E2(zz))).sum(1)) / (1 + z)


def r500_mpc(M, z):
    rc = 3 * (H0 * 1e3 / MPC) ** 2 * E2(z) / (8 * np.pi * G)
    return (3 * M * MSUN / (4 * np.pi * 500 * rc)) ** (1 / 3.) / MPC


def p500_kev(M, z):
    return 1.65e-3 * E2(z) ** (4 / 3.) * (M / 3e14) ** (2 / 3.)


def yunit(M, z):
    """sigma_T/(m_e c^2) P500 R500, a pure number."""
    return SIGT * (p500_kev(M, z) * 1e6) * (r500_mpc(M, z) * MPC) / MEC2


def c0_const(M=1e14, z=0.1, fb=FB):
    p = G * (M * MSUN) ** 2 / (4 * np.pi * (r500_mpc(M, z) * MPC) ** 4)      # J/m^3
    return MU / MUE * fb * p / KEV / 1e6 / p500_kev(M, z)


C0 = c0_const()

# ---------------------------------------------------------------- total mass: NFW in units of M500, R500


def g_nfw(u):
    u = np.asarray(u, float)
    return np.where(u < 1e-3, u * u / 2 - 2 * u ** 3 / 3 + 0.75 * u ** 4, np.log1p(u) - u / (1 + u))


def mfun(x, c):
    return g_nfw(c * x) / g_nfw(c)


def dmfun(x, c):
    return c * c * x / (1 + c * x) ** 2 / g_nfw(c)


_COSMO = None


def cosmo():
    """colossus cosmology without any file written in the home folder."""
    global _COSMO
    if _COSMO is None:
        from colossus.cosmology import cosmology
        _COSMO = cosmology.setCosmology("goc_blind", params=dict(flat=True, H0=H0, Om0=OM, Ob0=FB * OM, sigma8=0.81, ns=0.965),
                                        persistence="")
    return _COSMO


def c500_dj19(M, z):
    cosmo()
    from colossus.halo import concentration
    M = np.asarray(M, float)
    return concentration.concentration(M * H0 / 100., "500c", z, model="diemer19")


def xi_lin(r_com_mpc, z):
    """linear matter correlation function at comoving distance r (Mpc)."""
    return cosmo().correlationFunction(np.asarray(r_com_mpc) * H0 / 100., z)


# ---------------------------------------------------------------- projection, beam, rings
_GLU, _GLW = np.polynomial.legendre.leggauss(96)


def proj_shell(b, a, B, c):
    """Y(b) of gas with share 1 between a and B: 2 C0 int m m'/x^4 sqrt(x^2-b^2) dx, with x = b cosh(u)."""
    b = np.maximum(np.atleast_1d(np.asarray(b, float)), 1e-5)
    out = np.zeros_like(b)
    ok = b < B
    bb = b[ok]
    u0 = np.arccosh(np.maximum(a / bb, 1.0))
    u1 = np.arccosh(B / bb)
    u = 0.5 * (u1 - u0)[:, None] * _GLU + 0.5 * (u1 + u0)[:, None]
    x = bb[:, None] * np.cosh(u)
    t = bb[:, None] * np.sinh(u)
    f = mfun(x, c) * dmfun(x, c) / x ** 4 * t * t
    out[ok] = 2 * C0 * 0.5 * (u1 - u0) * (f * _GLW).sum(1)
    return out


def proj_neighbours(b, r500, z, xcut=XCUT, lmax_com=100.):
    """2 int xi_lin dl in units of R500, nothing inside xcut R500; along the line of sight out to lmax_com comoving Mpc."""
    b = np.atleast_1d(np.asarray(b, float))
    rg = np.geomspace(0.02, 1.5 * lmax_com, 500)
    xi = xi_lin(rg, z)
    L = lmax_com / (1 + z) / r500
    out = np.zeros_like(b)
    for i, bi in enumerate(b):
        q = max(bi, 0.05)
        l0 = np.sqrt(max(xcut ** 2 - bi ** 2, 0))
        s0, s1 = np.arcsinh(l0 / q), np.arcsinh(L / q)
        s = 0.5 * (s1 - s0) * _GLU + 0.5 * (s1 + s0)
        l = q * np.sinh(s)
        x = np.sqrt(l * l + bi * bi)
        out[i] = 2 * 0.5 * (s1 - s0) * (np.interp(x * r500 * (1 + z), rg, xi) * q * np.cosh(s) * _GLW).sum()
    return out


def smooth_rings(bg, Yg, sig, edg=EDG, nper=24):
    """Gaussian beam (sigma in units of R500) on circular profiles Yg[k, bg], then mean over the rings. bg uniform."""
    out = np.zeros((Yg.shape[0], len(edg) - 1))
    h = bg[1] - bg[0]
    u, w = np.polynomial.legendre.leggauss(nper)
    for j in range(len(edg) - 1):
        r = 0.5 * (edg[j + 1] - edg[j]) * u + 0.5 * (edg[j + 1] + edg[j])
        wr = w * r / (w * r).sum()
        for q in range(nper):
            i0 = max(int((r[q] - 7 * sig) / h), 0)
            i1 = min(int((r[q] + 7 * sig) / h) + 2, len(bg))
            bb = bg[i0:i1]
            ker = bb / sig ** 2 * np.exp(-(r[q] - bb) ** 2 / (2 * sig ** 2)) * i0e(r[q] * bb / sig ** 2)
            ker /= ker.sum()
            out[:, j] += wr[q] * (Yg[:, i0:i1] * ker).sum(1)
    return out


THG = np.geomspace(2.4, 26., 28)       # grid of theta500 (arcmin) on which the templates are made


def templates(c, r500, z, shells=SHELLS, edg=EDG, xcut=XCUT, beam=BEAM, thg=THG):
    """T[theta grid, k, ring]: gas shells with share 1, then the neighbours' term (unit: P500 per unit xi_lin)."""
    h = 0.004
    bg = np.arange(0, edg[-1] + 7 * beam / F2S / thg.min() + 3 * h, h)
    Y = [proj_shell(bg, shells[k], shells[k + 1], c) for k in range(len(shells) - 1)]
    bc = np.unique(np.concatenate([np.arange(0, max(xcut, 0.1), 0.1), np.abs(xcut + np.linspace(-0.1, 0.1, 41)), np.arange(xcut, bg[-1] + 0.1, 0.1)]))
    Y.append(np.interp(bg, bc, proj_neighbours(bc, r500, z, xcut)))
    Y = np.array(Y)
    return np.array([smooth_rings(bg, Y, beam / F2S / t, edg) for t in thg])


def at_theta(T, th, thg=THG):
    """linear interpolation in log theta500: per cluster templates [n, k, ring]."""
    l = np.interp(np.log(th), np.log(thg), np.arange(len(thg)))
    i = np.minimum(l.astype(int), len(thg) - 2)
    f = (l - i)[:, None, None]
    return T[i] * (1 - f) + T[i + 1] * f


# ---------------------------------------------------------------- the map and its blank areas
_MM = {}


def maps(kind="ComptonY"):
    if kind not in _MM:
        _MM[kind] = (np.memmap(os.path.join(MAPS, "south_%s.f32be" % kind), dtype=">f4", mode="r", shape=(NSOUTH, NCOL)),
                     np.memmap(os.path.join(MAPS, "strip_%s.f32be" % kind), dtype=">f4", mode="r", shape=(NROW - NSOUTH, NCOL)))
    return _MM[kind]


_DIST = None                            # distance (arcmin) from the nearest blank area on a grid of 10 x 10 pixels
MSTEP = 10


def blank_distance():
    """Blank = scatter of 10 neighbouring pixels of a row below BLANK, sampled every 10 rows, read in tiles of 1,200 columns."""
    global _DIST
    if _DIST is not None:
        return _DIST
    s, t = maps()
    rows = np.arange(MSTEP // 2, NROW, MSTEP)
    rs, rt = rows[rows < NSOUTH], rows[rows >= NSOUTH] - NSOUTH
    blank = np.zeros((len(rows), NCOL // MSTEP), bool)
    for c in range(0, NCOL, 1200):
        a = np.vstack([np.array(s[rs[0]:rs[-1] + 1:MSTEP, c:c + 1200], float), np.array(t[rt[0]:rt[-1] + 1:MSTEP, c:c + 1200], float)])
        a = a.reshape(len(rows), 1200 // MSTEP, MSTEP)
        bad = ~np.isfinite(a).all(2) | (a == 0).any(2)
        blank[:, c // MSTEP:(c + 1200) // MSTEP] = bad | (np.nan_to_num(a).std(2) < BLANK)
    d = np.radians((rows - 7559.5) / 120.)
    al = np.radians((21600 - (np.arange(NCOL // MSTEP) * MSTEP + (MSTEP - 1) / 2.)) / 120.)
    v = np.stack([np.cos(d)[:, None] * np.cos(al), np.cos(d)[:, None] * np.sin(al), np.broadcast_to(np.sin(d)[:, None], blank.shape)], -1)
    nb = np.roll(blank, 1, 1) & np.roll(blank, -1, 1)
    nb[1:] &= blank[:-1]
    nb[:-1] &= blank[1:]
    edge = blank & ~nb
    out = np.zeros(blank.shape, np.float32)
    q, _ = cKDTree(v[edge]).query(v[~blank], workers=NW)
    out[~blank] = 2 * np.degrees(np.arcsin(q / 2)) * 60
    _DIST = out
    return out


def disc_geometry(ra, dec, rmax):
    cd = np.cos(np.radians(dec))
    hw = np.degrees(np.arcsin(min(1., np.sin(np.radians(rmax / 60.)) / cd)))
    row0, col0 = 120 * dec + 7559.5, 21600 - 120 * ra
    r1, r2 = int(np.floor(row0 - 2 * rmax)), int(np.ceil(row0 + 2 * rmax)) + 1
    c1, c2 = int(np.floor(col0 - 120 * hw)), int(np.ceil(col0 + 120 * hw)) + 1
    d = np.radians((np.arange(r1, r2) - 7559.5) / 120.)
    da = np.radians((np.arange(c1, c2) - col0) / 120.)
    hav = np.sin(0.5 * (d - np.radians(dec)))[:, None] ** 2 + cd * np.cos(d)[:, None] * np.sin(0.5 * da)[None, :] ** 2
    r = 2 * np.degrees(np.arcsin(np.sqrt(hav))) * 60
    return r, r1, r2, c1, c2, da * cd, d - np.radians(dec)


def read_rect(r1, r2, c1, c2, kind="ComptonY"):
    """rows r1..r2-1, columns c1..c2-1 (columns wrap); rows off the map become nan."""
    s, t = maps(kind)
    out = np.full((r2 - r1, c2 - c1), np.nan)
    c = c1
    while c < c2:
        a = c % NCOL
        n = min(c2 - c, NCOL - a)
        for (m, off, nr) in ((s, 0, NSOUTH), (t, NSOUTH, NROW - NSOUTH)):
            p, q = max(r1 - off, 0), min(r2 - off, nr)
            if p < q:
                out[p + off - r1:q + off - r1, c - c1:c - c1 + n] = m[p:q, a:a + n]
        c += n
    return out


def good_pixels(y, r1, r2, c1, c2, rule="far"):
    if rule == "none":
        return np.isfinite(y) & (y != 0)
    if rule == "far":
        D = blank_distance()
        i = np.clip(np.rint((np.arange(r1, r2) - MSTEP // 2) / MSTEP).astype(int), 0, D.shape[0] - 1)
        j = np.rint((np.arange(c1, c2) - (MSTEP - 1) / 2.) / MSTEP).astype(int) % D.shape[1]
        return np.isfinite(y) & (y != 0) & (D[np.ix_(i, j)] > FAR)
    # rule = a number: scatter in 9 x 9 pixels above it (the simple cut)
    q = np.nan_to_num(y)
    m = uniform_filter(q, 9)
    return np.isfinite(y) & (y != 0) & (np.sqrt(np.maximum(uniform_filter(q * q, 9) - m * m, 0)) > float(rule))


def rings(ra, dec, th, kind="ComptonY", rule="far", extra=None, wedge=False, edg=EDG, others=None):
    """mean y in rings of x = r/theta500 over good pixels, None if a ring has less than 90 % good pixels; pixel scatter in 5 < x < 8.
    extra: circular profiles (r arcmin, value) averaged over the same pixels. wedge: rings within 45 degrees of the RA and of the Dec axis."""
    r, r1, r2, c1, c2, dx, dy = disc_geometry(ra, dec, edg[-1] * th)
    y = read_rect(r1, r2, c1, c2, kind)
    g = good_pixels(y, r1, r2, c1, c2, rule)
    k = r < edg[-1] * th
    r, y, g = r[k], y[k], g[k]
    x = r / th
    nj = len(edg) - 1
    j = np.searchsorted(edg, x, side="right") - 1
    nall = np.bincount(j, minlength=nj)[:nj]
    ng = np.bincount(j[g], minlength=nj)[:nj]
    if nall.min() == 0 or (ng < 0.9 * nall).any():
        return None
    if others is not None and len(others):                 # discs of other catalogue clusters taken out; at least half of every ring must stay
        d = (np.arange(r1, r2) - 7559.5) / 120.
        a = (21600 - np.arange(c1, c2)) / 120.
        v = np.stack(np.broadcast_arrays(np.cos(np.radians(d))[:, None] * np.cos(np.radians(a))[None], np.cos(np.radians(d))[:, None] * np.sin(np.radians(a))[None], np.sin(np.radians(d))[:, None]), -1)[k]
        for o in others:
            g &= ((v - unit(o[0], o[1])) ** 2).sum(1) > np.radians(o[2] / 60) ** 2
        ng = np.bincount(j[g], minlength=nj)[:nj]
        if (ng < 0.5 * nall).any():
            return None
    mean = np.bincount(j[g], y[g], minlength=nj)[:nj] / ng
    rms = y[g & (x >= 5)].std()
    ex = None
    if extra is not None:
        ex = np.array([np.bincount(j[g], np.interp(r[g], e[0], e[1]), minlength=nj)[:nj] / ng for e in extra])
    if wedge:
        a = (np.abs(dx)[None, :] > np.abs(dy)[:, None])[k]
        ex = np.array([np.bincount(j[g & q], y[g & q], minlength=nj)[:nj] / np.maximum(np.bincount(j[g & q], minlength=nj)[:nj], 1) for q in (a, ~a)])
    return mean, rms, ex


# ---------------------------------------------------------------- catalogue


def catalogue():
    t = fits.getdata(CAT, 1)
    f = lambda n: np.array(t[n], float)
    c = dict(ra=f("RA"), dec=f("DEC"), z=f("BEST_Z"), pcont=f("PCONT"), M=f("M500") * 1e13, Mg=f("MGAS500") * 1e11, R=f("R500") / 1e3,
             cts=f("CTS500"), Mlo=f("M500_L") * 1e13, Mhi=f("M500_H") * 1e13)
    c["th"] = np.full(len(c["z"]), np.nan)
    k = (c["M"] > 0) & (c["z"] > 0) & (c["R"] > 0)
    c["th"][k] = np.degrees(c["R"][k] / da_mpc(c["z"][k])) * 60
    c["sel"] = k & (c["pcont"] < 0.1) & (c["z"] > 0.04) & (c["z"] < 0.35) & (c["dec"] > -61) & (c["dec"] < 3) & (np.nan_to_num(c["th"]) > 2.5) & (c["Mg"] > 0)
    c["sel"] &= c["M"] >= BINS[0][1]
    return c


def sub(c, k):
    return {n: v[k] for n, v in c.items()}


def _job(a):
    return rings(a[0], a[1], a[2], **a[3])


def pool_map(f, jobs, chunk=8):
    blank_distance()                                       # made once, shared by the workers
    with get_context("fork").Pool(NW) as p:
        return p.map(f, jobs, chunksize=chunk)


def extract(c, **kw):
    """profiles of all clusters of a table; returns the table of those kept, Y = y/yunit, w."""
    res = pool_map(_job, [(c["ra"][i], c["dec"][i], c["th"][i], kw) for i in range(len(c["z"]))])
    k = np.array([r is not None for r in res])
    d = sub(c, k)
    d["y"] = np.array([r[0] for r in res if r is not None])
    d["rms"] = np.array([r[1] for r in res if r is not None])
    if res[int(np.argmax(k))][2] is not None:
        d["ex"] = np.array([r[2] for r in res if r is not None])
    d["yu"] = yunit(d["M"], d["z"])
    d["w"] = weights(d["M"], d["z"], d["th"], d["rms"])
    return d


# ---------------------------------------------------------------- stack and fit


def weights(M, z, th, rms):
    return (p500_kev(M, z) * r500_mpc(M, z) * th) ** 2 / rms ** 2


def mm(a, b):
    """matrix product. numpy with Apple's Accelerate raises false divide/overflow flags in matmul, so the flags are off and the result is checked."""
    with np.errstate(all="ignore"):
        o = a @ b
    if not np.isfinite(o).all():
        raise FloatingPointError("matrix product not finite")
    return o


def gls(D, d, Ci):
    A = mm(mm(D.T, Ci), D)
    p = np.linalg.solve(A, mm(mm(D.T, Ci), d))
    r = d - mm(D, p)
    return p, float(mm(mm(r, Ci), r))


def share_between(p, c, shells, x1, x2):
    """gas between x1 and x2 over 0.156 of the total mass there"""
    lo, hi = np.maximum(shells[:-1], x1), np.minimum(shells[1:], x2)
    dm = np.where(hi > lo, mfun(np.maximum(hi, 1e-9), c) - mfun(np.maximum(lo, 1e-9), c), 0.)
    return (p[..., :len(shells) - 1] * dm).sum(-1) / dm.sum()


def read_shares(p, c, shells=SHELLS):
    return share_between(p, c, shells, 0, 1), share_between(p, c, shells, 1, 2), share_between(p, c, shells, 2, 4)


def analyse(Y, w, th, M, z, nboot=1000, seed=1, shells=SHELLS, c=None, cov=None, edg=EDG, xcut=XCUT, beam=BEAM, use=None, neigh=True, full=False, T=None):
    """Y[n, ring] = y / yunit per cluster, w = weights. Fit of the weighted mean; errors from resampling whole clusters."""
    n = len(w)
    Mm, zm = (w * M).sum() / w.sum(), (w * z).sum() / w.sum()
    if c is None:
        c = float(c500_dj19(Mm, zm))
    if T is None:
        T = templates(c, r500_mpc(Mm, zm), zm, shells, edg, xcut, beam)
    ns = len(shells) - 1
    Ti = at_theta(T, th)                                   # n, k, ring
    if not neigh:
        Ti = Ti[:, :ns]
    nk = Ti.shape[1]
    rng = np.random.default_rng(seed)
    W = np.array([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nboot)], float) * w
    WS = W.sum(1)
    Yb = mm(W, Y) / WS[:, None]
    Tb = (mm(W, Ti.reshape(n, -1)) / WS[:, None]).reshape(nboot, nk, -1)
    Ym = mm(w, Y) / w.sum()
    if np.abs(Ym - np.einsum("i,ij->j", w, Y, optimize=False) / w.sum()).max() > 1e-10 * np.abs(Ym).max():
        raise FloatingPointError("matrix product differs from the plain sum")
    Tm = np.tensordot(w, Ti, (0, 0)) / w.sum()
    C = np.cov(Yb.T) if cov is None else cov
    if use is None:
        use = np.ones(Y.shape[1], bool)
    Ci = np.linalg.inv(C[np.ix_(use, use)])
    one = np.ones(int(use.sum()))
    D = np.column_stack([Tm[:, use].T, one])
    p, chi2 = gls(D, Ym[use], Ci)
    pb = np.array([gls(np.column_stack([Tb[i][:, use].T, one]), Yb[i][use], Ci)[0] for i in range(nboot)])
    si, so, sf = read_shares(p, c, shells)
    bi, bo, bf = read_shares(pb, c, shells)
    A, bA = (p[ns], pb[:, ns]) if neigh else (0., np.zeros(nboot))
    q = np.array([bi, bo, bf, bA])
    e = q.std(1, ddof=1)
    with np.errstate(all="ignore"):
        R = np.nan_to_num(np.corrcoef(q))
    phys = p500_kev(Mm, zm) * 1e6                          # neighbours' amplitude in meV/cm^3 per unit xi_lin (keV -> meV: 1e6)
    out = dict(n=int(n), neff=float(w.sum() ** 2 / (w ** 2).sum()), M=float(Mm), z=float(zm), th=float((w * th).sum() / w.sum()), c500=float(c),
               s_in=float(si), e_in=float(e[0]), s_out=float(so), e_out=float(e[1]), s_far=float(sf), e_far=float(e[2]),
               A=float(A), e_A=float(e[3]), A_meV=float(A * phys), e_A_meV=float(e[3] * phys), const=float(p[-1]), e_const=float(pb[:, -1].std(ddof=1)),
               corr=np.round(R, 3).tolist(), chi2=float(chi2), dof=int(use.sum() - D.shape[1]),
               diff=float(so - si), e_diff=float((bo - bi).std(ddof=1)), shells=[float(v) for v in p[:ns]], e_shells=[float(v) for v in pb[:, :ns].std(0, ddof=1)])
    out["sig_diff"] = out["diff"] / out["e_diff"]
    if full:
        out["_"] = dict(Ym=Ym, C=C, D=D, p=p, pb=pb, q=q, T=T)
    return out


def bin_of(d, b, M=None):
    M = d["M"] if M is None else M
    return (M >= b[1]) & (M < b[2])


def run_bins(d, Y=None, w=None, bins=BINS, **kw):
    Y = d["y"] / d["yu"][:, None] if Y is None else Y
    w = d["w"] if w is None else w
    o = {}
    for b in bins:
        k = bin_of(d, b)
        o[b[0]] = analyse(Y[k], w[k], d["th"][k], d["M"][k], d["z"][k], **kw)
    return o


def line(n, r):
    return ("%-7s n %4d (eff %4.0f) M %.3e z %.3f th500 %5.2f c %.2f | s_in %+.3f +- %.3f  s_out %+.3f +- %.3f  s_far %+.3f +- %.3f  A %+.2e +- %.1e "
            "| out-in %+.3f +- %.3f = %+.1f sigma | chi2 %.1f / %d" % (n, r["n"], r["neff"], r["M"], r["z"], r["th"], r["c500"], r["s_in"], r["e_in"], r["s_out"],
                                                                      r["e_out"], r["s_far"], r["e_far"], r["A"], r["e_A"], r["diff"], r["e_diff"], r["sig_diff"], r["chi2"], r["dof"]))


# ---------------------------------------------------------------- made-up clusters: pressure planted by a separate route


def planted_profiles(M, z, th, c):
    """Beam-smoothed y(r arcmin) of a made-up cluster, by brute force in SI and without the template code:
    integrate dP/dr = -rho G M/r^2 inwards on a fine grid, sum P_e along the line of sight, smooth with a two-dimensional Gauss-Hermite rule.
    Returns [gas inside R500, gas from 1 to 4 R500], each with the full cosmic share."""
    R = r500_mpc(M, z) * MPC
    x = np.concatenate([np.geomspace(2e-4, 0.02, 60, endpoint=False), np.linspace(0.02, 4.0, 1600)])
    r = x * R
    Mt = M * MSUN * mfun(x, c)
    rs = R / c
    rho = M * MSUN / (4 * np.pi * rs ** 3 * g_nfw(c)) / ((r / rs) * (1 + r / rs) ** 2)
    out = []
    lg = np.concatenate([[0], np.geomspace(1e-3, 4.0, 260)])
    b = np.concatenate([np.linspace(0, 0.3, 40, endpoint=False), np.linspace(0.3, 4.05, 260)])
    gu, gw = np.polynomial.hermite.hermgauss(24)
    sig = BEAM / F2S / th
    X, V = np.meshgrid(gu, gu, indexing="ij")
    WW = np.outer(gw, gw) / np.pi
    rb = np.concatenate([np.linspace(0, 4.0 + 4 * sig, 170), [4.0 + 4 * sig + 0.01, 60.]])
    for lo, hi in ((0., 1.), (1., 4.)):
        k = (x > lo) & (x <= hi)
        dP = np.where(k, FB * rho, 0) * G * Mt / r ** 2
        seg = 0.5 * (dP[1:] + dP[:-1]) * np.diff(r)
        P = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.]]) * MU / MUE      # electron pressure, J/m^3
        dd = np.sqrt(b[:, None] ** 2 + lg[None, :] ** 2)
        Pl = np.interp(dd, x, P, left=P[0], right=0.)
        yb = 2 * np.trapz(Pl, lg * R, axis=1) * SIGT / (MEC2 * KEV)
        s = np.sqrt((rb[:, None, None] + np.sqrt(2) * sig * X) ** 2 + (np.sqrt(2) * sig * V) ** 2)
        ys = (np.interp(s, b, yb, right=0.) * WW).sum((1, 2))
        ys[-2:] = 0
        out.append((rb * th, ys))
    return out


# ---------------------------------------------------------------- output


def save(key, val):
    d = json.load(open(JS)) if os.path.exists(JS) else {}
    d[key] = val
    json.dump(d, open(JS, "w"), indent=1)


def load(key=None):
    d = json.load(open(JS)) if os.path.exists(JS) else {}
    return d if key is None else d.get(key)


# ================================================================ stages


def st_geometry():
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    print("== GEOMETRY ==")
    h = fits.Header.fromfile(os.path.join(MAPS, "header_ComptonY.fits"), endcard=True, padding=True)
    w = WCS(h)
    rng = np.random.default_rng(1)
    ra, de = rng.uniform(0, 360, 20000), rng.uniform(-62.9, 3.9, 20000)
    px, py = w.all_world2pix(ra, de, 0)
    dx = (px - (21600 - 120 * ra) + 21600) % NCOL - 21600
    print("pixel formula against astropy WCS: largest difference %.1e (columns), %.1e (rows) pixel" % (np.abs(dx).max(), np.abs(py - (120 * de + 7559.5)).max()))
    worst = 0
    for _ in range(20):
        r0, d0 = rng.uniform(0, 360), rng.uniform(-60, 2)
        r = disc_geometry(r0, d0, 30.)[0]
        q = np.sort(r[r < 30])
        row0, col0 = 120 * d0 + 7559.5, 21600 - 120 * r0
        jj, ii = np.meshgrid(np.arange(int(col0) - 160, int(col0) + 161), np.arange(int(row0) - 70, int(row0) + 71))
        a, b = w.all_pix2world(jj % NCOL, ii, 0)
        s = SkyCoord(a, b, unit="deg").separation(SkyCoord(r0, d0, unit="deg")).arcmin
        s = np.sort(s[s < 30])
        worst = max(worst, np.abs(q - s).max() if len(q) == len(s) else 99)
    print("distance of every pixel in 20 random discs against astropy: largest difference %.1e arcmin" % worst)
    c = catalogue()
    k = c["sel"]
    q = c["R"][k] / r500_mpc(c["M"][k], c["z"][k])
    print("catalogue R500 / R500 from M500 (H0 70, Om 0.3): %.4f to %.4f" % (q.min(), q.max()))
    print("selected before the map cut:", int(k.sum()), {b[0]: int((k & bin_of(c, b)).sum()) for b in BINS})
    save("geometry", dict(dcol=float(np.abs(dx).max()), pix_dist_arcmin=float(worst), before_map_cut={b[0]: int((k & bin_of(c, b)).sum()) for b in BINS}))


def st_mask():
    print("== GOOD PIXELS ==")
    D = blank_distance()
    rows = np.arange(MSTEP // 2, NROW, MSTEP)
    cd = np.cos(np.radians((rows - 7559.5) / 120.))[:, None] * np.ones(D.shape[1])
    a = cd * (MSTEP / 120.) ** 2
    print("area of the two map pieces %.0f deg^2: blank %.0f, taper (within %.0f arcmin of blank) %.0f, good %.0f" % (a.sum(), a[D == 0].sum(), FAR, a[(D > 0) & (D <= FAR)].sum(), a[D > FAR].sum()))
    # local scatter against distance from blank, at random places
    rng = np.random.default_rng(2)
    n = 24000
    i, j = rng.integers(1, D.shape[0] - 1, n), rng.integers(1, D.shape[1] - 1, n)
    s, t = maps()
    v = np.zeros(n)
    for q in range(n):
        r, c = rows[i[q]], j[q] * MSTEP + 5
        m, o = (s, 0) if r < NSOUTH - 4 else (t, NSOUTH)
        r = max(r - o, 4)
        v[q] = np.array(m[r - 4:r + 5, c - 4:c + 5], float).std()
    d = D[i, j]
    ref = np.median(v[d > 150])
    print("scatter in 9 x 9 pixels at random places, median by distance from blank (arcmin), in units of %.2e (beyond 150):" % ref)
    tab = []
    for lo in range(0, 160, 10):
        q = (d > lo) & (d <= lo + 10)
        tab.append([lo, float(np.median(v[q]) / ref), float((v[q] > 1.5e-6).mean())])
        print("   %3d-%3d: %.3f ; share of places that pass a plain cut at 1.5e-6: %.2f" % (lo, lo + 10, tab[-1][1], tab[-1][2]))
    print("blank places: median scatter %.1e, 99.9th percentile %.1e ; good places: 0.1th percentile %.1e" % (np.median(v[d == 0]), np.percentile(v[d == 0], 99.9), np.percentile(v[d > FAR], 0.1)))
    save("mask", dict(area_blank=float(a[D == 0].sum()), area_taper=float(a[(D > 0) & (D <= FAR)].sum()), area_good=float(a[D > FAR].sum()), scatter_vs_distance=tab, ref=float(ref)))


def st_physics():
    print("== PHYSICS: the pressure caused by a shell of gas ==")
    print("C0 = (0.59/1.14) 0.156 G M500^2/(4 pi R500^4)/P500 = %.5f ; for M 5e13, z 0.3: %.5f ; (2/3)(0.156/0.175) = %.5f" % (C0, c0_const(5e13, .3), 2 / 3. * .156 / .175))
    x = np.geomspace(0.1, 3, 7)
    xx = np.geomspace(0.1, 400, 200001)
    I = np.array([np.trapz(np.where(xx >= a, 1 / xx ** 3, 0), xx) for a in x])
    print("isothermal sphere (m = x), where the answer is P = rho_gas sigma^2: largest error %.1e" % np.abs(I * 2 * x ** 2 - 1).max())
    c = 2.7
    sh = np.array([0.3, 0.5, 0.6, 1.1, 0.8])
    x = np.linspace(1e-3, 4, 400001)
    s = sh[np.clip(np.searchsorted(SHELLS, x, side="right") - 1, 0, 4)]
    f = C0 * s * mfun(x, c) * dmfun(x, c) / x ** 4
    P = np.concatenate([np.cumsum((0.5 * (f[1:] + f[:-1]) * np.diff(x))[::-1])[::-1], [0]])
    dP = np.gradient(P, x)
    worst = 0
    for k in range(5):
        i = (x >= SHELLS[k]) & (x <= SHELLS[k + 1])
        got = np.trapz(-dP[i] * x[i] ** 4 / (C0 * mfun(x[i], c)), x[i])
        worst = max(worst, abs(got / (sh[k] * (mfun(SHELLS[k + 1], c) - mfun(max(SHELLS[k], 1e-3), c))) - 1))
    print("gas mass of each of the five shells, back from the pressure it causes (int -r^4 dP/dr / GM dr): largest relative error %.1e" % worst)
    L = 3 * np.trapz(P * x ** 2, x)
    Rr = np.trapz(C0 * s * mfun(x, c) * dmfun(x, c) / x, x)
    print("virial identity 3 int P dV = int rho_gas (GM/r) dV: left/right - 1 = %.1e" % (L / Rr - 1))
    b = np.linspace(0, 4, 8001)
    Yb = sum(sh[k] * proj_shell(b, SHELLS[k], SHELLS[k + 1], c) for k in range(5))
    pr = np.trapz(2 * np.pi * b * Yb, b) / np.trapz(4 * np.pi * x ** 2 * P, x) - 1
    print("projected total / volume integral of the pressure - 1 = %.1e" % pr)
    print("templates (shares 0.6 inside, 1.17 from 1 to 4 R500) against a brute-force cluster in SI on real 0.5 arcmin pixels, ratio - 1 per ring to 2.75 R500:")
    rng = np.random.default_rng(5)
    big = 0
    for M, z in ((1e14, 0.08), (1.2e14, 0.15), (4e14, 0.3), (6e14, 0.1)):
        th = np.degrees(r500_mpc(M, z) / da_mpc(z)[0]) * 60
        cc = float(c500_dj19(M, z))
        t = at_theta(templates(cc, r500_mpc(M, z), z), np.array([th]))[0]
        model = np.array([0.6, 0.6, 0.6, 1.17, 1.17]) @ t[:5]
        a, o = planted_profiles(M, z, th, cc)
        got = np.zeros(NA)
        for _ in range(100):                                # the centre anywhere in its pixel, any declination
            r = disc_geometry(rng.uniform(0, 360), rng.uniform(-60, 2), 8 * th)[0].ravel()
            r = r[r < 8 * th]
            j = np.searchsorted(EDG, r / th, side="right") - 1
            got += np.bincount(j, 0.6 * np.interp(r, *a) + 1.17 * np.interp(r, *o), minlength=NA)[:NA] / np.bincount(j, minlength=NA)[:NA] / 100
        q = got[:9] / yunit(M, z) / model[:9] - 1
        big = max(big, np.abs(q).max())
        print("   M %.1e z %.2f theta500 %5.2f c500 %.2f: %s" % (M, z, th, cc, " ".join("%+.3f" % v for v in q[:9])))
    print("largest: %.4f" % big)
    save("physics", dict(C0=float(C0), mass_back=float(worst), virial=float(L / Rr - 1), projection=float(pr), template_vs_brute=float(big)))


def passes(a):
    """does the disc of 8 theta500 have at least 90 % good pixels in every ring? (the map value itself is not used)"""
    ra, dec, th = a
    r, r1, r2, c1, c2, _, _ = disc_geometry(ra, dec, EDG[-1] * th)
    inside = np.zeros((r2 - r1, c2 - c1))
    lo, hi = max(-r1, 0), min(r2, NROW) - r1
    inside[lo:hi] = 1.
    g = good_pixels(np.where(inside > 0, 1., np.nan), r1, r2, c1, c2)
    k = r < EDG[-1] * th
    j = np.searchsorted(EDG, r[k] / th, side="right") - 1
    na, ng = np.bincount(j, minlength=NA)[:NA], np.bincount(j[g[k]], minlength=NA)[:NA]
    return bool(na.min() > 0 and (ng >= 0.9 * na).all())


def sample():
    """clusters of the three bins that pass the map cut; no map value is looked at"""
    c = catalogue()
    c = sub(c, c["sel"])
    k = np.array(pool_map(passes, list(zip(c["ra"], c["dec"], c["th"]))))
    return sub(c, k)


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


_TREE = None


def cluster_tree():
    """all 12,247 clusters of the catalogue"""
    global _TREE
    if _TREE is None:
        c = catalogue()
        _TREE = cKDTree(unit(c["ra"], c["dec"]))
    return _TREE


def random_place(rng, th, empty=2.0):
    """uniform on the sky, -61 < Dec < 3, the catalogue's half of the sky (l > 180), no catalogue cluster within `empty` theta500"""
    D = blank_distance()
    from astropy.coordinates import SkyCoord
    while True:
        dec = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-61)), np.sin(np.radians(3)))))
        ra = rng.uniform(0, 360)
        i, j = int(round((120 * dec + 7559.5 - 5) / MSTEP)), int(round((21600 - 120 * ra - 4.5) / MSTEP)) % D.shape[1]
        if D[i, j] <= FAR or _gal_l(ra, dec) < 180:
            continue
        if empty > 0 and cluster_tree().query(unit(ra, dec))[0] < np.radians(empty * th / 60):
            continue
        return ra, dec


def _gal_l(ra, dec):
    """galactic longitude in degrees (J2000 pole and node)"""
    a, d = np.radians(ra - 192.85948), np.radians(dec)
    dp = np.radians(27.12825)
    x = np.cos(d) * np.sin(a)
    y = np.sin(d) * np.cos(dp) - np.cos(d) * np.sin(dp) * np.cos(a)
    return (122.93192 - np.degrees(np.arctan2(x, y))) % 360


def _mockjob(a):
    """one made-up cluster at a random empty place: noise rings, scatter, planted rings (inside, outside)"""
    seed, th, prof, empty = a
    rng = np.random.default_rng(seed)
    while True:
        ra, dec = random_place(rng, th, empty)
        q = rings(ra, dec, th, extra=prof)
        if q is not None:
            return q


def _plantjob(a):
    M, z, th = a
    return planted_profiles(M, z, th, float(c500_dj19(M, z)))


def planted_table(c):
    cosmo()
    return pool_map(_plantjob, list(zip(c["M"], c["z"], c["th"])))


def st_mocksum():
    """what came back: medians over the mocks, scatter between mocks against the resampling error, and the null"""
    print("== KNOWN ANSWERS: planted 0.6 inside; A = 1.17 from 1 to 4 R500, B = 0.6 everywhere; noise from random empty places ==")
    out = {}
    for key in ("mocks", "mocks_any_place"):
        d = load(key)
        if not d:
            continue
        print("%s: %d mocks" % (key, len(d)))
        out[key] = {}
        for b in BINS:
            for nm, ti, to, tf in (("null", 0, 0, 0), ("A", .6, 1.17, 1.17), ("B", .6, .6, .6)):
                v = {q: np.array([d[m][b[0]][nm][q] for m in d]) for q in d["0"][b[0]][nm]}
                n = len(v["s_in"])
                r = dict(n=n, median_s_in=np.median(v["s_in"]), median_s_out=np.median(v["s_out"]), median_s_far=np.median(v["s_far"]), median_diff=np.median(v["diff"]),
                         mean_s_in=v["s_in"].mean(), mean_s_out=v["s_out"].mean(), mean_s_far=v["s_far"].mean(), sd_s_in=v["s_in"].std(ddof=1), sd_s_out=v["s_out"].std(ddof=1),
                         sd_s_far=v["s_far"].std(ddof=1), sd_diff=v["diff"].std(ddof=1), sd_A=v["A"].std(ddof=1), mean_A=v["A"].mean(), err_s_in=np.median(v["e_in"]), err_s_out=np.median(v["e_out"]), err_s_far=np.median(v["e_far"]),
                         err_diff=np.median(v["e_diff"]), err_A=np.median(v["e_A"]), chi2=np.median(v["chi2"]), neff=np.median(v["neff"]),
                         pull_in=((v["s_in"] - ti) / v["e_in"]).std(ddof=1), pull_out=((v["s_out"] - to) / v["e_out"]).std(ddof=1), worst_pull=float(max(np.abs((v["s_in"] - ti) / v["e_in"]).max(), np.abs((v["s_out"] - to) / v["e_out"]).max())))
                r = {a: float(x) for a, x in r.items()}
                r["within_0p05"] = bool(abs(r["median_s_in"] - ti) <= .05 and abs(r["median_s_out"] - to) <= .05)
                out[key][b[0] + "_" + nm] = r
                print("  %-7s %-4s median s_in %+.3f s_out %+.3f s_far %+.3f (planted %.2f %.2f %.2f) within 0.05: %-5s | mean %+.3f %+.3f %+.3f | scatter between mocks %.3f %.3f %.3f, resampling error %.3f %.3f %.3f | out-in scatter %.3f error %.3f | chi2 %.1f"
                      % (b[0], nm, r["median_s_in"], r["median_s_out"], r["median_s_far"], ti, to, tf, r["within_0p05"], r["mean_s_in"], r["mean_s_out"], r["mean_s_far"], r["sd_s_in"], r["sd_s_out"], r["sd_s_far"],
                         r["err_s_in"], r["err_s_out"], r["err_s_far"], r["sd_diff"], r["err_diff"], r["chi2"]))
    save("mock_summary", out)


def st_mocks(m0, m1, empty="2.0"):
    """known answers: the clusters of the sample at random empty places, with gas planted by the separate route"""
    m0, m1, empty = int(m0), int(m1), float(empty)
    key = "mocks" if empty > 0 else "mocks_any_place"
    c = sample()
    cosmo()
    cluster_tree()
    prof = planted_table(c)
    yu = yunit(c["M"], c["z"])
    TT = {}
    for m in range(m0, m1):
        res = pool_map(_mockjob, [((77, m, i, int(empty * 10)), c["th"][i], prof[i], empty) for i in range(len(yu))])
        N = np.array([r[0] for r in res]) / yu[:, None]
        w = weights(c["M"], c["z"], c["th"], np.array([r[1] for r in res]))
        I, O = (np.array([r[2][q] for r in res]) / yu[:, None] for q in (0, 1))
        rec = {}
        for b in BINS:
            k = bin_of(c, b)
            rec[b[0]] = {}
            for nm, Y in (("null", N), ("A", N + 0.6 * I + 1.17 * O), ("B", N + 0.6 * I + 0.6 * O)):
                r = analyse(Y[k], w[k], c["th"][k], c["M"][k], c["z"][k], seed=1000 + m)
                rec[b[0]][nm] = {q: r[q] for q in ("s_in", "e_in", "s_out", "e_out", "s_far", "e_far", "A", "e_A", "diff", "e_diff", "chi2", "neff")}
        d = load(key) or {}
        d[str(m)] = rec
        save(key, d)
        print("%s %2d: " % (key, m) + "  ".join("%s null %+.3f %+.3f A %.3f %.3f B %.3f %.3f" % (b[0], *[rec[b[0]][n][q] for n in ("null", "A", "B") for q in ("s_in", "s_out")]) for b in BINS), flush=True)


def st_real():
    print("== PART 1: THE REAL CLUSTERS, rules as written ==")
    c = catalogue()
    d = extract(sub(c, c["sel"]))
    r = run_bins(d, full=True)
    for b in BINS:
        q = r[b[0]]
        print(line(b[0], q))
        print("        neighbours' amplitude %.2f +- %.2f meV/cm^3 per unit xi_lin ; constant %+.2e +- %.1e ; shells %s" % (q["A_meV"], q["e_A_meV"], q["const"], q["e_const"], " ".join("%.2f+-%.2f" % v for v in zip(q["shells"], q["e_shells"]))))
        print("        correlations: in-out %+.2f in-far %+.2f out-far %+.2f in-A %+.2f out-A %+.2f far-A %+.2f" % (q["corr"][0][1], q["corr"][0][2], q["corr"][1][2], q["corr"][0][3], q["corr"][1][3], q["corr"][2][3]))
        g = q.pop("_")
        e = np.sqrt(np.diag(g["C"]))
        q["ring_Y"], q["ring_err"], q["ring_model"] = [[float(v) for v in x] for x in (g["Ym"], e, g["D"] @ g["p"])]
        print("        ring   " + " ".join("%8.2f" % x for x in XM))
        print("        Y      " + " ".join("%8.4f" % x for x in g["Ym"]))
        print("        error  " + " ".join("%8.4f" % x for x in e))
        print("        model  " + " ".join("%8.4f" % x for x in g["D"] @ g["p"]))
    save("real", r)


def centre_distance(c):
    D = blank_distance()
    i = np.rint((120 * c["dec"] + 7559.5 - MSTEP // 2) / MSTEP).astype(int)
    j = np.rint((21600 - 120 * c["ra"] - (MSTEP - 1) / 2.) / MSTEP).astype(int) % D.shape[1]
    return D[i, j]


def st_x_cut():
    """own check 1, not in the rules: which pixels count as good"""
    print("== OWN CHECK 1 (not in the rules): the cut for good pixels ==")
    c = catalogue()
    c0 = sub(c, c["sel"])
    out = {}
    for nm, rule in (("my cut: > 90 arcmin from blank", "far"), ("9x9 scatter > 1.5e-6", "1.5e-6"), ("9x9 scatter > 2.5e-6", "2.5e-6"), ("no cut", "none")):
        d = extract(c0, rule=rule)
        r = run_bins(d)
        out[nm] = r
        far = centre_distance(d)
        print("-- %s: %d clusters" % (nm, len(d["z"])))
        for b in BINS:
            k = bin_of(d, b)
            t = far[k] <= FAR
            print("   " + line(b[0], r[b[0]]))
            r[b[0]]["taper_n"], r[b[0]]["taper_weight"] = int(t.sum()), float(d["w"][k][t].sum() / d["w"][k].sum())
            print("           on the taper (centre within 90 arcmin of blank): %d clusters with %.1f %% of the weight" % (t.sum(), 100 * r[b[0]]["taper_weight"]))
        if rule == "1.5e-6":
            print("-- the same plain cut, without the clusters centred on the taper (what is left differs from my cut only by discs whose outer rings reach the taper):")
            out[nm + ", none centred on the taper"] = {}
            for b in BINS:
                k = bin_of(d, b) & (far > FAR)
                q = analyse(d["y"][k] / d["yu"][k][:, None], d["w"][k], d["th"][k], d["M"][k], d["z"][k])
                print("   " + line(b[0], q))
                out[nm + ", none centred on the taper"][b[0]] = q
            # is the signal itself dimmed? mean of (y inside R500 minus y at 5 to 8 R500) of clusters by distance from blank, against clusters in full map
            ar = np.diff(EDG ** 2)
            a = (d["y"][:, :4] * ar[:4]).sum(1) / ar[:4].sum() - (d["y"][:, 12:] * ar[12:]).sum(1) / ar[12:].sum()
            a, u = a / d["yu"], (d["yu"] * d["th"]) ** 2
            k0 = bin_of(d, (0, 1.5e14, 1e18))
            ref = (u * a)[k0 & (far > FAR)].sum() / u[k0 & (far > FAR)].sum()
            tab = []
            rng = np.random.default_rng(8)
            for lo, hi in ((0, 40), (40, 60), (60, 90), (90, 120), (120, 1e9)):
                i = np.where(k0 & (far > lo) & (far <= hi))[0]
                if len(i) < 3:
                    continue
                v = (u * a)[i].sum() / u[i].sum() / ref
                e = np.std([(lambda q: (u * a)[q].sum() / u[q].sum() / ref)(rng.choice(i, len(i))) for _ in range(500)], ddof=1)
                tab.append([lo, min(hi, 9999), len(i), float(v), float(e), float(np.median(d["rms"][i]) / np.median(d["rms"][k0 & (far > FAR)]))])
                print("   signal inside R500 of middle and heavy clusters centred %3.0f to %4.0f arcmin from blank, relative to those beyond 90: %.2f +- %.2f (%d clusters) ; pixel scatter %.2f" % (lo, min(hi, 9999), v, e, len(i), tab[-1][5]))
            out["signal_by_distance"] = tab
    save("x_cut", out)


def brief(nm, r):
    return ("   %-34s n %4d eff %4.0f | s_in %+.3f +- %.3f  s_out %+.3f +- %.3f  s_far %+.3f +- %.3f | out-in %+.3f +- %.3f = %+.1f sigma | chi2 %.1f / %d"
            % (nm, r["n"], r["neff"], r["s_in"], r["e_in"], r["s_out"], r["e_out"], r["s_far"], r["e_far"], r["diff"], r["e_diff"], r["sig_diff"], r["chi2"], r["dof"]))


def st_x_few():
    """own check 2, not in the rules: do a few clusters carry the result?"""
    print("== OWN CHECK 2 (not in the rules): a few clusters dominating ==")
    c = catalogue()
    d = extract(sub(c, c["sel"]))
    Y = d["y"] / d["yu"][:, None]
    out = {}
    for b in BINS:
        k = np.where(bin_of(d, b))[0]
        w = d["w"][k]
        base = analyse(Y[k], w, d["th"][k], d["M"][k], d["z"][k], full=True)
        C, T, c5 = base["_"]["C"], base["_"]["T"], base["c500"]
        Ci = np.linalg.inv(C)
        Ti = at_theta(T, d["th"][k])
        one = np.ones(NA)
        jk = []
        for i in range(len(k)):
            q = np.delete(np.arange(len(k)), i)
            D = np.column_stack([(np.tensordot(w[q], Ti[q], (0, 0)) / w[q].sum()).T, one])
            pp = gls(D, mm(w[q], Y[k][q]) / w[q].sum(), Ci)[0]
            jk.append(read_shares(pp, c5)[:2])
        jk = np.array(jk) - np.array([base["s_in"], base["s_out"]])
        n = len(k)
        o = np.argsort(w)[::-1]
        print("-- %s: the 10 heaviest weights carry %.0f %%, the 30 heaviest %.0f %% ; leave-one-out error s_in %.3f s_out %.3f" % (b[0], 100 * w[o[:10]].sum() / w.sum(), 100 * w[o[:30]].sum() / w.sum(),
              np.sqrt((n - 1) / n * ((jk[:, 0] - jk[:, 0].mean()) ** 2).sum()), np.sqrt((n - 1) / n * ((jk[:, 1] - jk[:, 1].mean()) ** 2).sum())))
        dd = jk[:, 1] - jk[:, 0]
        t = np.argsort(-np.abs(dd))[:5]
        print("   largest single shifts of out-in when one cluster is left out: " + "  ".join("%+.3f (M %.2e z %.3f th %.1f)" % (dd[i], d["M"][k[i]], d["z"][k[i]], d["th"][k[i]]) for i in t))
        out[b[0]] = {}
        base.pop("_")
        cut = lambda q: analyse(Y[k][q], w[q], d["th"][k][q], d["M"][k][q], d["z"][k][q])
        res = [("all", base), ("without the 10 heaviest weights", cut(o[10:])), ("without the 30 heaviest weights", cut(o[30:]))]
        wc = w.copy()
        for _ in range(200):
            wc = np.minimum(wc, 0.005 * wc.sum())
        res.append(("no weight above 0.5 %", analyse(Y[k], wc, d["th"][k], d["M"][k], d["z"][k])))
        up = np.argsort(dd)[:5]                             # leaving these out lowers out-in most
        dn = np.argsort(-dd)[:5]
        res.append(("without the 5 that raise out-in most", cut(np.setdiff1d(np.arange(n), up))))
        res.append(("without the 5 that lower out-in most", cut(np.setdiff1d(np.arange(n), dn))))
        for nm, r in res:
            print(brief(nm, r))
            out[b[0]][nm] = r
    save("x_few", out)


def st_x_shells():
    """own check 3, not in the rules: shells, neighbours, beam, covariance, rings used"""
    print("== OWN CHECK 3 (not in the rules): shells, neighbours' term, beam, covariance, rings ==")
    c = catalogue()
    d = extract(sub(c, c["sel"]))
    Y = d["y"] / d["yu"][:, None]
    out = {}
    noise = load("noise_cov")
    for b in BINS:
        k = bin_of(d, b)
        a = (Y[k], d["w"][k], d["th"][k], d["M"][k], d["z"][k])
        res = [("as in the rules", analyse(*a)),
               ("one inner shell 0-0.3", analyse(*a, shells=np.array([0, .3, 1, 2, 4.]))),
               ("one shell 0-1", analyse(*a, shells=np.array([0, 1, 2, 4.]))),
               ("shells 0-.15-.3-.6-1-2-4", analyse(*a, shells=np.array([0, .15, .3, .6, 1, 2, 4.]))),
               ("no neighbours' term", analyse(*a, neigh=False)),
               ("beam 1.4 arcmin", analyse(*a, beam=1.4)),
               ("beam 1.8 arcmin", analyse(*a, beam=1.8)),
               ("without the first ring", analyse(*a, use=XM > 0.25)),
               ("rings inside 5 R500 only", analyse(*a, use=XM < 5)),
               ("rings weighted by own error only", analyse(*a, cov=np.diag(np.diag(analyse(*a, full=True, nboot=1000)["_"]["C"]))))]
        if noise:
            res.append(("covariance from empty places", analyse(*a, cov=np.array(noise[b[0]]))))
        print("-- " + b[0])
        out[b[0]] = {}
        for nm, r in res:
            print(brief(nm, r) + "   (chi2 not meaningful)" * ("own error" in nm))
            out[b[0]][nm] = r
    save("x_shells", out)


def st_noise(m0="50", m1="62"):
    """covariance of the stacked rings from empty places alone (no cluster in it)"""
    c = sample()
    cluster_tree()
    acc = {b[0]: [] for b in BINS}
    prof = [[(np.array([0., 99.]), np.zeros(2))]] * len(c["z"])
    yu = yunit(c["M"], c["z"])
    for m in range(int(m0), int(m1)):
        res = pool_map(_mockjob, [((77, m, i, 0), c["th"][i], prof[i], 0.) for i in range(len(yu))])
        N = np.array([r[0] for r in res]) / yu[:, None]
        w = weights(c["M"], c["z"], c["th"], np.array([r[1] for r in res]))
        for b in BINS:
            k = bin_of(c, b)
            v = N[k] - mm(w[k], N[k]) / w[k].sum()
            acc[b[0]].append(np.einsum("i,ij,ik->jk", w[k] ** 2, v, v) / w[k].sum() ** 2)
    save("noise_cov", {n: np.mean(v, 0).tolist() for n, v in acc.items()})
    r = load("real")
    print("== error of the stacked rings from empty places alone against the resampling of the real clusters ==")
    for b in BINS:
        e = np.sqrt(np.diag(np.mean(acc[b[0]], 0)))
        print("   %-7s ratio (real/empty) per ring: %s" % (b[0], " ".join("%.2f" % v for v in np.array(r[b[0]]["ring_err"]) / e)))


def st_x_wedge():
    """own check 4, not in the rules: is the stack round? a filter in the map that removes modes along one axis would show here"""
    print("== OWN CHECK 4 (not in the rules): quarter discs along RA against quarter discs along Dec ==")
    c = catalogue()
    d = extract(sub(c, c["sel"]), wedge=True)
    out = {}
    for b in BINS:
        k = bin_of(d, b)
        yu = d["yu"][k][:, None]
        A, B = d["ex"][k][:, 0] / yu, d["ex"][k][:, 1] / yu
        w = d["w"][k]
        df = mm(w, A - B) / w.sum()
        rng = np.random.default_rng(3)
        bs = np.array([(lambda q: mm(w[q], (A - B)[q]) / w[q].sum())(rng.integers(0, len(w), len(w))) for _ in range(1000)])
        e = bs.std(0, ddof=1)
        Ci = np.linalg.inv(np.cov(bs.T))
        print("-- %s: RA minus Dec in sigma per ring: %s ; chi2 %.1f / %d" % (b[0], " ".join("%+.1f" % v for v in df / e), mm(mm(df, Ci), df), NA))
        ra = analyse(A, w, d["th"][k], d["M"][k], d["z"][k])
        de = analyse(B, w, d["th"][k], d["M"][k], d["z"][k])
        print(brief("along RA", ra))
        print(brief("along Dec", de))
        out[b[0]] = dict(RA=ra, Dec=de, chi2_round=float(mm(mm(df, Ci), df)))
    save("x_wedge", out)


def st_x_inner():
    """own check 3b, not in the rules: the two innermost shells cannot be told apart by the beam"""
    from scipy.optimize import lsq_linear
    print("== OWN CHECK 3b (not in the rules): the inner shells ==")
    c = catalogue()
    d = extract(sub(c, c["sel"]))
    Y = d["y"] / d["yu"][:, None]
    out = {}
    for b in BINS:
        k = bin_of(d, b)
        a = (Y[k], d["w"][k], d["th"][k], d["M"][k], d["z"][k])
        r = analyse(*a, full=True)
        g = r.pop("_")
        cc = r["c500"]
        x = np.geomspace(0.02, 4, 4000)
        f = C0 * np.array(r["shells"])[np.clip(np.searchsorted(SHELLS, x, side="right") - 1, 0, 4)] * mfun(x, cc) * dmfun(x, cc) / x ** 4
        P = np.concatenate([np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(x))[::-1])[::-1], [0]])
        neg = x[P < 0]
        co = np.corrcoef(g["pb"].T)
        print("-- %s: correlation of the shares in 0-0.15 and 0.15-0.3: %.3f ; lowest pressure of the best fit %.2f P500%s" % (b[0], co[0, 1], P.min(), " (negative from %.2f to %.2f R500)" % (neg.min(), neg.max()) if len(neg) else ""))
        out[b[0]] = {"rules": r, "corr_inner_shells": float(co[0, 1]), "lowest_pressure": float(P.min())}
        # the same fit with no share below zero, resampled
        Lc = np.linalg.cholesky(np.linalg.inv(g["C"])).T
        lo = np.r_[np.zeros(5), -np.inf, -np.inf]
        n = int(k.sum())
        rng = np.random.default_rng(1)
        Ti = at_theta(g["T"], d["th"][k])
        w = d["w"][k]
        pos = []
        for i in range(301):
            ww = w if i == 0 else w * np.bincount(rng.integers(0, n, n), minlength=n)
            D = np.column_stack([(np.tensordot(ww, Ti, (0, 0)) / ww.sum()).T, np.ones(NA)])
            sc = np.sqrt((mm(Lc, D) ** 2).sum(0))
            q = lsq_linear(mm(Lc, D) / sc, mm(Lc, mm(ww, Y[k]) / ww.sum()), bounds=(lo, np.inf)).x / sc
            pos.append(read_shares(q, cc))
        pos = np.array(pos)
        e = pos[1:].std(0, ddof=1)
        dd = pos[:, 1] - pos[:, 0]
        print("   no share below zero:              s_in %.3f +- %.3f  s_out %.3f +- %.3f  s_far %.3f +- %.3f | out-in %+.3f +- %.3f = %+.1f sigma ; resamplings with out-in < 0: %d of 300" % (pos[0, 0], e[0], pos[0, 1], e[1], pos[0, 2], e[2], dd[0], dd[1:].std(ddof=1), dd[0] / dd[1:].std(ddof=1), (dd[1:] < 0).sum()))
        out[b[0]]["no_negative_share"] = dict(s_in=float(pos[0, 0]), e_in=float(e[0]), s_out=float(pos[0, 1]), e_out=float(e[1]), diff=float(dd[0]), e_diff=float(dd[1:].std(ddof=1)))
        for nm, sh in (("one inner shell 0-0.3", [0, .3, 1, 2, 4.]), ("0-.3-.6-1-2-4", [0, .3, .6, 1, 2, 4.]), ("0-.4-1-2-4", [0, .4, 1, 2, 4.]), ("0-.2-1-2-4", [0, .2, 1, 2, 4.])):
            q = analyse(*a, shells=np.array(sh))
            print(brief(nm, q) + "   shells " + " ".join("%.2f+-%.2f" % v for v in zip(q["shells"], q["e_shells"])))
            out[b[0]][nm] = q
    save("x_inner", out)


def _scatjob(a):
    ra, dec, th, M, z, Mt = a
    tt = th * (Mt / M) ** (1 / 3.)
    pr = planted_profiles(Mt, z, tt, float(c500_dj19(Mt, z)))
    q = rings(ra, dec, th, extra=pr)
    return q[2]


def st_x_scatter(nreal="4"):
    """own check 5, not in the rules: the true masses scatter about the catalogue's; no noise, shares planted as 0.4 or 0.6 everywhere"""
    print("== OWN CHECK 5 (not in the rules): scatter of the true mass about the catalogue mass, planted without noise ==")
    c = sample()
    cosmo()
    real = load("real")
    d = extract(c)
    s0 = 0.5 * np.log(c["Mhi"] / c["Mlo"])
    out = {}
    for nm, f in (("none", None), ("the catalogue's own error", 1.), ("0.4 in ln M", 0.4)):
        acc = {b[0]: [] for b in BINS}
        for m in range(1 if f is None else int(nreal)):
            rng = np.random.default_rng((9, m))
            sg = 0 if f is None else (s0 if f == 1. else f)
            Mt = c["M"] * np.exp(sg * rng.normal(size=len(c["M"])))
            I = np.array(pool_map(_scatjob, list(zip(c["ra"], c["dec"], c["th"], c["M"], c["z"], Mt)))) / d["yu"][:, None, None]
            for b in BINS:
                k = bin_of(c, b)
                g = analyse(d["y"][k] / d["yu"][k][:, None], d["w"][k], d["th"][k], d["M"][k], d["z"][k], full=True, nboot=1000)["_"]["C"] if m == 0 and f is None else np.array(out["C"][b[0]])
                if m == 0 and f is None:
                    out.setdefault("C", {})[b[0]] = g.tolist()
                r = [analyse(a * I[k][:, 0] + o * I[k][:, 1], d["w"][k], d["th"][k], d["M"][k], d["z"][k], cov=g, nboot=2) for a, o in ((.6, .6), (.3, .9))]
                acc[b[0]].append([r[0]["s_in"], r[0]["s_out"], r[0]["s_far"], r[1]["s_in"], r[1]["s_out"], r[1]["s_far"]])
        out[nm] = {}
        for b in BINS:
            v = np.array(acc[b[0]])
            u = v.mean(0)
            k = bin_of(c, b)
            sc = 0. if f is None else (np.median(s0[k]) if f == 1. else f)
            print("   scatter %-26s %-7s (%.2f in ln M): planted 0.6/0.6 -> s_in %.3f s_out %.3f s_far %.3f ; planted 0.3/0.9 -> %.3f %.3f %.3f%s" % (nm, b[0], sc, *u, "" if len(v) == 1 else "   (+- %.3f %.3f between draws)" % (v[:, 0].std(ddof=1), v[:, 1].std(ddof=1))))
            out[nm][b[0]] = [float(q) for q in u]
    out.pop("C")
    save("x_scatter", out)


def st_null(m0, m1, empty="2.0"):
    """the same clusters at random places, many times; no gas planted; covariance from empty places, no resampling"""
    c = sample()
    cluster_tree()
    empty = float(empty)
    cov = load("noise_cov")
    yu = yunit(c["M"], c["z"])
    prof = [(np.array([0., 99.]), np.zeros(2))]
    key = "null_empty" if empty > 0 else "null_any_place"
    d = load(key) or {}
    TT = {}
    for m in range(int(m0), int(m1)):
        res = pool_map(_mockjob, [((177, m, i, int(empty * 10)), c["th"][i], prof, empty) for i in range(len(yu))])
        N = np.array([r[0] for r in res]) / yu[:, None]
        w = weights(c["M"], c["z"], c["th"], np.array([r[1] for r in res]))
        rec = {}
        for b in BINS:
            k = bin_of(c, b)
            if b[0] not in TT:                              # templates once, at the bin's mean
                TT[b[0]] = analyse(N[k], w[k], c["th"][k], c["M"][k], c["z"][k], nboot=2, cov=np.array(cov[b[0]]), full=True)["_"]["T"]
            o = []
            for sh in (SHELLS, np.array([0, .3, 1, 2, 4.])):
                r = analyse(N[k], w[k], c["th"][k], c["M"][k], c["z"][k], nboot=2, cov=np.array(cov[b[0]]), shells=sh, T=TT[b[0]] if len(sh) == 6 else merge_inner(TT[b[0]]))
                o += [r["s_in"], r["s_out"], r["s_far"], r["A"]]
            rec[b[0]] = o
        d[str(m)] = rec
    save(key, d)
    print("%s: %d realisations so far" % (key, len(d)))


def merge_inner(T):
    """templates with the shells 0-0.15 and 0.15-0.3 joined"""
    return np.concatenate([T[:, :1] + T[:, 1:2], T[:, 2:]], 1)


def st_nullsum():
    print("== NULL: the same clusters at random places, nothing planted ==")
    out = {}
    for key, nm in (("null_empty", "empty places (no catalogue cluster within 2 theta500)"), ("null_any_place", "any place in the footprint")):
        d = load(key)
        if not d:
            continue
        print("%s, %d realisations: mean +- error of the mean ; scatter of one realisation" % (nm, len(d)))
        out[key] = {}
        for b in BINS:
            v = np.array([d[m][b[0]] for m in d])
            n = len(v)
            e = v.std(0, ddof=1)
            mu = v.mean(0)
            df = v[:, 1] - v[:, 0]
            print("   %-7s s_in %+.3f +- %.3f ; %.3f   s_out %+.3f +- %.3f ; %.3f   s_far %+.3f +- %.3f ; %.3f   out-in %+.3f +- %.3f ; %.3f   A %+.1e +- %.1e ; %.1e | beyond 3 sigma: s_in %d, s_out %d"
                  % (b[0], mu[0], e[0] / n ** .5, e[0], mu[1], e[1] / n ** .5, e[1], mu[2], e[2] / n ** .5, e[2], df.mean(), df.std(ddof=1) / n ** .5, df.std(ddof=1), mu[3], e[3] / n ** .5, e[3],
                     (np.abs(v[:, 0]) > 3 * e[0]).sum(), (np.abs(v[:, 1]) > 3 * e[1]).sum()))
            d2 = v[:, 5] - v[:, 4]
            print("           inner shells joined: s_in %+.3f +- %.3f ; %.3f   s_out %+.3f +- %.3f ; %.3f   out-in %+.3f +- %.3f ; %.3f" % (mu[4], e[4] / n ** .5, e[4], mu[5], e[5] / n ** .5, e[5], d2.mean(), d2.std(ddof=1) / n ** .5, d2.std(ddof=1)))
            out[key][b[0]] = dict(n=n, mean=mu.tolist(), sd=e.tolist(), order=["s_in", "s_out", "s_far", "A", "s_in inner joined", "s_out inner joined", "s_far inner joined", "A inner joined"],
                                  diff=float(df.mean()), sd_diff=float(df.std(ddof=1)), sd_diff_joined=float(d2.std(ddof=1)))
    D = blank_distance()
    rows = np.arange(MSTEP // 2, NROW, MSTEP)
    de = (rows - 7559.5) / 120.
    al = (21600 - (np.arange(D.shape[1]) * MSTEP + (MSTEP - 1) / 2.)) / 120.
    L = _gal_l(al[None, :], de[:, None])
    A = float(((np.cos(np.radians(de)) * (MSTEP / 120.) ** 2)[:, None] * ((D > FAR) & (L > 180) & (de > -61)[:, None] & (de < 3)[:, None])).sum())
    c = sample()
    ar = {b[0]: [float((np.pi * (q * c["th"][bin_of(c, b)] / 60) ** 2).sum()) for q in (2, 8)] for b in BINS}
    print("sky the places are drawn from: %.0f deg^2. One realisation covers, summed over its discs, out to 2 and out to 8 theta500: %s deg^2." % (A, " ; ".join("%s %.0f and %.0f" % (n, *v) for n, v in ar.items())))
    print("so 100 realisations use the same sky over and over, most of all in the outer rings: the errors of the means above are too small for s_far and for the light bin")
    out["area_deg2"], out["area_of_one_realisation"] = A, ar
    save("null_summary", out)


def st_word():
    """the word of the light bin by the frozen rule, base case only"""
    print("== WORD OF THE LIGHT BIN, my reading of the frozen rule, base case only ==")
    out = {}
    for nm, r in (("as in the rules", load("real")["light"]), ("own variant, one inner shell 0-0.3", load("x_shells")["light"]["one inner shell 0-0.3"])):
        t = (r["e_out"] ** 2 + (0.24 * r["s_out"]) ** 2) ** 0.5
        if r["sig_diff"] >= 3:
            w = "FOUND OUTSIDE" if r["s_out"] + 2 * t >= 0.92 else "SOME FOUND"
        elif r["sig_diff"] < 2 and (0.92 - r["s_out"]) / t >= 3:
            w = "MISSING THERE TOO, if the turbulence bracket (not run) keeps s_out 3 sigma below 0.92"
        else:
            w = "UNDECIDED"
        print("   %-36s out-in %+.3f +- %.3f = %.2f sigma ; s_out %.3f +- %.3f (with the 24 %% mass-scale error), %.1f sigma below 0.92 -> %s" % (nm, r["diff"], r["e_diff"], r["sig_diff"], r["s_out"], t, (0.92 - r["s_out"]) / t, w))
        out[nm] = dict(word=w, sig_diff=r["sig_diff"], s_out=r["s_out"], e_out_with_mass_scale=t, below_092=(0.92 - r["s_out"]) / t)
    print("   not run (told to stop): the rules' list of variations, the turbulence bracket, the two-sided check, Part 2 and Part 3. So [FRAGILE] is not judged here.")
    save("word", out)


def st_same():
    """the mocks and nulls in blind.json were made while the program was still growing: do they come back with the final code?"""
    d, n = load("mocks")["0"], load("null_empty")["0"]
    st_mocks("0", "1")
    e = load("mocks")["0"]
    big = max(abs(d[b][k][q] - e[b][k][q]) for b in d for k in d[b] for q in d[b][k])
    st_null("0", "1", "2")
    m = load("null_empty")["0"]
    print("== mock 0 and null 0 made again with the final code: largest change of any number %.1e and %.1e ==" % (big, max(abs(x - y) for b in n for x, y in zip(n[b], m[b]))))


if __name__ == "__main__":
    t0 = time.time()
    globals()["st_" + sys.argv[1]](*sys.argv[2:])
    print("[%s: %.0f s]" % (" ".join(sys.argv[1:]), time.time() - t0), flush=True)
