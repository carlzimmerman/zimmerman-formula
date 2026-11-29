"""ICG1 tilted-ring, harmonic, asymmetric-drift and grading helpers (FROZEN_CRITERIA.md sections 3, 5, 6; amendment A1).
kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
EXT = os.path.join(REPO, "_external_data", "icg1"); LGJ = os.path.join(REPO, "_external_data", "lgj1", "lt_ic1613")
OH_RA, OH_DE = 16.2066667, 2.1372500            # 01 04 49.6 +02 08 14.1
OH_VSYS, OH_PA, OH_I = -232.2, 73.7, 48.0
BMAJ, BMIN = 3.6642e-3 * 3600, 3.0514e-3 * 3600  # cube HISTORY CLEAN beam (arcsec)
PIX = 6.0
PPB = 1.1331 * BMAJ * BMIN / PIX ** 2
BEAM = math.sqrt(BMAJ * BMIN)

def load_vf():
    d = np.load(os.path.join(EXT, "icg1_vf.npz"), allow_pickle=False)
    wcs = json.loads(str(d["wcs"])); B = int(d["B"])
    ny, nx = d["vg"].shape
    jj, ii = np.mgrid[0:ny, 0:nx]
    xo = ii * B + (B + 1) / 2.0; yo = jj * B + (B + 1) / 2.0           # 1-based original pixel coordinates of bin centres
    ex = (xo - wcs["CRPIX1"]) * wcs["CDELT1"] * 3600 - (OH_RA - wcs["CRVAL1"]) * math.cos(math.radians(wcs["CRVAL2"])) * 3600
    ny_ = (yo - wcs["CRPIX2"]) * wcs["CDELT2"] * 3600 - (OH_DE - wcs["CRVAL2"]) * 3600
    out = {k: d[k] for k in d.files if k not in ("wcs", "B")}
    out["ex"] = ex; out["ny"] = ny_; out["wcs"] = wcs
    return out

def geom_coords(ex, ny, g):
    """g = dict(x0, y0 (arcsec E / N of Oh centre), pa (deg), inc (deg)) -> R (arcsec), cos th, sin th."""
    dx = ex - g["x0"]; dy = ny - g["y0"]; pa = math.radians(g["pa"]); ci = math.cos(math.radians(g["inc"]))
    X = dx * math.sin(pa) + dy * math.cos(pa); Y = (-dx * math.cos(pa) + dy * math.sin(pa)) / ci
    R = np.hypot(X, Y); Rs = np.maximum(R, 1e-6)
    return R, X / Rs, Y / Rs

class TR:
    """tilted-ring fitter on a fixed pixel set (A1)."""
    ppb = PPB
    def __init__(self, ex, ny, v, ev, edges, wfix, sig_nc=0.0, mult=None):
        self.ex, self.ny, self.v, self.ev = ex, ny, v, ev
        self.edges = edges; self.nr = len(edges) - 1; self.wfix = wfix
        self.sig_nc = sig_nc; self.mult = np.ones_like(v) if mult is None else mult
        self.centres = 0.5 * (edges[1:] + edges[:-1])
    def w(self):
        return self.wfix * self.mult / (self.ev ** 2 + self.sig_nc ** 2)
    def ringidx(self, R):
        return np.clip(np.searchsorted(self.edges, R, side="right") - 1, 0, self.nr - 1)
    def solve(self, g, vsys, fixV=None, return_all=False):
        R, c, s = geom_coords(self.ex, self.ny, g); si = math.sin(math.radians(g["inc"]))
        k = self.ringidx(R); w = self.w(); y = self.v - vsys
        a = si * c; b = si * s
        if fixV is not None:
            Vr = np.interp(R, self.centres, fixV)
            y2 = y - a * Vr
            Sbb = np.bincount(k, w * b * b, self.nr); Sby = np.bincount(k, w * b * y2, self.nr)
            Ve = np.where(Sbb > 0, Sby / np.maximum(Sbb, 1e-300), 0)
            res = y2 - b * Ve[k]; Vrot = np.asarray(fixV, float)
        else:
            Saa = np.bincount(k, w * a * a, self.nr); Sab = np.bincount(k, w * a * b, self.nr); Sbb = np.bincount(k, w * b * b, self.nr)
            Say = np.bincount(k, w * a * y, self.nr); Sby = np.bincount(k, w * b * y, self.nr)
            det = Saa * Sbb - Sab ** 2; ok = det > 1e-30 * np.maximum(Saa * Sbb, 1e-300)
            Vrot = np.where(ok, (Sbb * Say - Sab * Sby) / np.where(ok, det, 1), 0)
            Ve = np.where(ok, (Saa * Sby - Sab * Say) / np.where(ok, det, 1), 0)
            res = y - a * Vrot[k] - b * Ve[k]
        chi = float(np.sum(w * res * res))
        if return_all:
            # per-ring formal errors on Vrot
            if fixV is None:
                eV = np.sqrt(np.where(ok, Sbb / np.where(ok, det, 1), np.inf))
            else:
                eV = np.zeros(self.nr)
            return chi, Vrot, Ve, eV, res, R, c, s, k
        return chi
    def fit(self, g0, vsys0, free=("x0", "y0", "pa", "vsys"), fixV=None, inc=None):
        names = list(free)
        def unpack(p):
            g = dict(g0); vs = vsys0
            for n, val in zip(names, p):
                if n == "vsys": vs = val
                else: g[n] = val
            if inc is not None: g["inc"] = inc
            return g, vs
        def f(p):
            g, vs = unpack(p)
            if not (3 < g["inc"] < 87): return 1e30
            return self.solve(g, vs, fixV=fixV)
        p0 = [vsys0 if n == "vsys" else g0[n] for n in names]
        step = {"x0": 10.0, "y0": 10.0, "pa": 5.0, "vsys": 2.0, "inc": 8.0}
        sim = [p0] + [[p0[j] + (step[names[j]] if j == m else 0) for j in range(len(names))] for m in range(len(names))]
        r = minimize(f, p0, method="Nelder-Mead", options=dict(initial_simplex=np.array(sim), xatol=1e-3, fatol=1e-4,
                                                                maxiter=4000, maxfev=8000))
        r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-5, maxiter=4000, maxfev=8000))
        g, vs = unpack(r.x)
        return g, vs, float(r.fun)

def harmonics(res_v, R, c, s, k, nr, w):
    """per ring LS of v - Vsys = c0 + sum_m (c_m cos m th + s_m sin m th), m = 1..3; th from (c, s)."""
    th = np.arctan2(s, c)
    cols = [np.ones_like(th)] + [f(m * th) for m in (1, 2, 3) for f in (np.cos, np.sin)]
    A = np.stack(cols, 1)
    out = np.full((nr, 7), np.nan)
    for r in range(nr):
        m = k == r
        if m.sum() < 12: continue
        ww = np.sqrt(w[m]); coef, *_ = np.linalg.lstsq(A[m] * ww[:, None], res_v[m] * ww, rcond=None)
        out[r] = coef
    return out                      # columns: c0, c1, s1, c2, s2, c3, s3

def mom0_profile(edges_arcsec, g, mom0=None):
    """azimuthal mean of LGJ1's NA moment-0 map (1.5" pixels, blanks as 0) in rings at geometry g (copied method)."""
    fn = os.path.join(LGJ, "IC1613_NA_X0_P_R.FITS")
    d0 = fits.getdata(fn)[0, 0].astype(float); h = fits.getheader(fn)
    ny, nx = d0.shape; pix = abs(h["CDELT1"]) * 3600
    yy, xx = np.mgrid[0:ny, 0:nx]
    ex = -((xx + 1 - h["CRPIX1"]) * pix) - (OH_RA - h["CRVAL1"]) * math.cos(math.radians(h["CRVAL2"])) * 3600
    ny_ = (yy + 1 - h["CRPIX2"]) * pix - (OH_DE - h["CRVAL2"]) * 3600
    R, _, _ = geom_coords(ex, ny_, g)
    d0f = np.where(np.isfinite(d0), d0, 0.0)
    beam_pix = math.pi * BMAJ * BMIN / (4 * math.log(2)) / pix ** 2
    S_tot = float(np.sum(d0f)) / beam_pix / 1e3
    k = np.searchsorted(edges_arcsec, R.ravel(), side="right") - 1
    ok = (k >= 0) & (k < len(edges_arcsec) - 1)
    n = np.bincount(k[ok], minlength=len(edges_arcsec) - 1); sm = np.bincount(k[ok], d0f.ravel()[ok], len(edges_arcsec) - 1)
    prof = np.where(n > 0, sm / np.maximum(n, 1), 0.0)
    return np.maximum(prof, 0), S_tot

def smooth_R(R, y, fwhm=60.0):
    dR = np.median(np.diff(R)); return gaussian_filter1d(y, fwhm / 2.355 / dR, mode="nearest")

def ad_term(R, Sig, sig, mode="full"):
    """sigma^2 (-dln Sigma/dlnR - dln sigma^2/dlnR) on the ring grid (km/s)^2; smoothed FWHM 60" (Section 5)."""
    S = np.maximum(smooth_R(R, Sig), 1e-30 * np.max(Sig)); s2 = np.maximum(smooth_R(R, sig ** 2), 1e-6)
    lR = np.log(R)
    dS = np.gradient(np.log(S), lR); ds = np.gradient(np.log(s2), lR)
    if mode == "const_sigma": ds = 0 * ds
    return s2 * (-dS - ds)
