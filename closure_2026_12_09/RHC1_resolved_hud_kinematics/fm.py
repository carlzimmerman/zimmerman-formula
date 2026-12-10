"""RHC1 forward model (FM): one 3-D tilted-ring model for every cube (HUDs, AGC 114905, SPARC controls, mocks).
Spec: FROZEN_CRITERIA.md section 3.  No network.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.

Model.  Axisymmetric disc, rings on a node grid R_k (width = half the beam major axis).  Between nodes V(R) and the
face-on flux density A(R) are linear (tent basis), so the model cube is linear in the ring amplitudes A_k, which are
solved by non-negative least squares at every step.  Non-linear parameters: v_sys, PA, i, sigma (one velocity dispersion
per galaxy) and V_k.  Vertical structure: sech^2(z/z0) with z0 fixed (criteria), five-node quadrature; each layer is a
thin inclined disc displaced by z sin i along the projected minor axis.  Line profile: Gaussian integrated over each
channel (boxcar), then every channel convolved with the elliptical Gaussian beam (FFT).  Fit: scipy least_squares on
(model - data)/rms inside the fit region, plus a Gaussian prior on i from the HI morphology.
"""
import math, warnings
import numpy as np
warnings.filterwarnings("ignore", message=".*encountered in matmul")   # spurious Accelerate BLAS warnings (numpy 1.26, macOS)
from scipy import ndimage, optimize, special, fft as sfft
from astropy.io import fits

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19                    # RAW10's constants
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
HE = 1.33
WORKERS = -1
def nu_B(y): y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / y)

# ------------------------------------------------------------------------------------------------ cube I/O
def load_cube(path, vel_override=None):
    """Return dict(data[nv,ny,nx] Jy/beam, v[nv] km/s ascending, pix arcsec, beam (bmaj,bmin,bpa) arcsec/deg)."""
    with fits.open(path) as h:
        hd = h[0].header; d = np.asarray(h[0].data, float)
        bt = h["BEAMS"].data if "BEAMS" in [x.name for x in h] else None
    d = np.squeeze(d)
    if d.ndim != 3: raise ValueError(f"cube has ndim {d.ndim}")
    n3 = hd["NAXIS3"] if hd.get("NAXIS3", 1) == d.shape[0] else d.shape[0]
    crv, cdl, crp = hd["CRVAL3"], hd["CDELT3"], hd["CRPIX3"]
    ctype = str(hd.get("CTYPE3", "")).upper(); cunit = str(hd.get("CUNIT3", "")).strip().lower()
    ax = crv + (np.arange(n3) + 1 - crp) * cdl
    if "FREQ" in ctype:
        f0 = hd.get("RESTFRQ", hd.get("RESTFREQ", 1.420405751e9))
        vo = 299792.458 * (f0 / ax - 1.0)                             # optical velocity
        zc = float(np.median(vo)) / 299792.458
        v = vo / (1.0 + zc)                                           # differences = rest-frame velocities (cz kept ~)
    else:
        v = ax / 1000.0 if (cunit in ("m/s", "m s-1") or (cunit == "" and abs(cdl) > 50)) else ax
    if vel_override is not None: v = vel_override
    pix = abs(hd["CDELT2"]) * 3600.0
    bmaj = hd.get("BMAJ"); bmin = hd.get("BMIN"); bpa = hd.get("BPA", 0.0)
    if bmaj is None and bt is not None:                               # CASA per-plane beams (arcsec): median beam
        bmaj = float(np.median(bt["BMAJ"])) / 3600.0; bmin = float(np.median(bt["BMIN"])) / 3600.0; bpa = float(np.median(bt["BPA"]))
    if bmaj is None:                                                  # AIPS: beam in HISTORY 'CLEAN BMAJ= ... BMIN= ... BPA='
        import re
        hl = [str(x) for x in hd.get("HISTORY", []) if "BMAJ" in str(x)]
        if hl:
            m = re.search(r"BMAJ=\s*([0-9.E+-]+)\s+BMIN=\s*([0-9.E+-]+)\s+BPA=\s*([0-9.E+-]+)", hl[-1])
            if m: bmaj, bmin, bpa = float(m.group(1)), float(m.group(2)), float(m.group(3))
    if bmaj is None: raise ValueError("no BMAJ in header")
    bmaj *= 3600.0; bmin *= 3600.0
    unit = str(hd.get("BUNIT", "")).upper()
    if "MJY" in unit: d = d / 1000.0
    d = np.nan_to_num(d, nan=0.0)
    if v[1] < v[0]: v = v[::-1]; d = d[::-1]
    return dict(data=d, v=v, dv=float(abs(v[1] - v[0])), pix=pix, beam=(bmaj, bmin, bpa), header=hd)

def robust_rms(d):
    x = d[np.isfinite(d) & (d != 0)]; neg = x[x < 0]
    return float(np.sqrt(np.mean(neg * neg))) if neg.size > 100 else float(1.4826 * np.median(np.abs(x - np.median(x))))

def beam_kernel(beam, pix, shape):
    """Normalised (sum 1) elliptical Gaussian on the cube's spatial grid, FFT ready.  bpa east of north."""
    bmaj, bmin, bpa = beam; sx = bmin / pix / 2.3548; sy = bmaj / pix / 2.3548; th = math.radians(bpa)
    ny, nx = shape; y = np.fft.fftfreq(ny) * ny; x = np.fft.fftfreq(nx) * nx; X, Y = np.meshgrid(x, y)
    # sky: +y north, +x east = -RA pixel; a PA rotation that matches the image orientation within the symmetric kernel
    xr = X * math.cos(th) + Y * math.sin(th); yr = -X * math.sin(th) + Y * math.cos(th)
    k = np.exp(-0.5 * (xr / sx) ** 2 - 0.5 * (yr / sy) ** 2); return sfft.rfft2(k / k.sum())

def beam_area_pix(beam, pix): return 1.1331 * beam[0] * beam[1] / pix ** 2

# ------------------------------------------------------------------------------------------------ mask and morphology
def make_mask(cube, rms, nsig=3.0, smooth_beams=1.0):
    d = cube["data"]; pix = cube["pix"]; bm = cube["beam"]
    s = smooth_beams * bm[0] / pix / 2.3548
    ds = ndimage.gaussian_filter(d, (1.0, s, s))
    rs = robust_rms(ds)
    m = ds > nsig * rs
    lab, n = ndimage.label(m)
    if n == 0: return m
    sizes = ndimage.sum(np.abs(d), lab, range(1, n + 1)); keep = 1 + int(np.argmax(sizes))
    m = lab == keep
    return ndimage.binary_dilation(m, iterations=1)

def moments(cube, mask):
    d = np.where(mask, cube["data"], 0.0); v = cube["v"]; dv = cube["dv"]
    m0 = d.sum(0) * dv                                                     # Jy/beam km/s
    with np.errstate(invalid="ignore", divide="ignore"):
        m1 = (d * v[:, None, None]).sum(0) * dv / m0
    return m0, m1

def morphology(cube, mask, rms, q0=0.15):
    """Flux-weighted second moments of moment 0 (positive pixels in mask footprint), beam deconvolved -> q, PA, i."""
    m0, _ = moments(cube, mask); foot = mask.any(0) & (m0 > 0)
    y, x = np.nonzero(foot); w = m0[foot]
    xc = float(np.sum(w * x) / w.sum()); yc = float(np.sum(w * y) / w.sum())
    dx = x - xc; dy = y - yc
    Ixx = np.sum(w * dx * dx) / w.sum(); Iyy = np.sum(w * dy * dy) / w.sum(); Ixy = np.sum(w * dx * dy) / w.sum()
    ev, evec = np.linalg.eigh(np.array([[Ixx, Ixy], [Ixy, Iyy]]))
    bsig2 = ((cube["beam"][0] * cube["beam"][1]) ** 0.5 / cube["pix"] / 2.3548) ** 2
    a2 = max(ev[1] - bsig2, 1e-3); b2 = max(ev[0] - bsig2, 1e-3 * a2)
    q = math.sqrt(min(b2 / a2, 1.0)); c2 = (q * q - q0 * q0) / (1 - q0 * q0)
    inc = math.degrees(math.acos(math.sqrt(min(max(c2, 0.0), 1.0))))
    vx, vy = evec[:, 1]; pa_morph = math.degrees(math.atan2(-vx, vy)) % 180.0     # major axis, east of north (x = -RA)
    return dict(xc=xc, yc=yc, q=q, inc=inc, pa_morph=pa_morph, a_pix=math.sqrt(a2), b_pix=math.sqrt(b2))

def kin_pa(cube, mask, xc, yc):
    """Direction of the receding major axis from a plane fit to moment 1 (east of north, 0-360)."""
    m0, m1 = moments(cube, mask); ok = np.isfinite(m1) & (m0 > 0)
    y, x = np.nonzero(ok); A = np.c_[np.ones(x.size), x - xc, y - yc]; w = m0[ok]
    c, *_ = np.linalg.lstsq(A * w[:, None] ** 0.5, m1[ok] * w ** 0.5, rcond=None)
    gx, gy = c[1], c[2]                                    # gradient in pixel frame; receding direction
    return math.degrees(math.atan2(-gx, gy)) % 360.0, float(np.sum(w * m1[ok]) / w.sum())

# ------------------------------------------------------------------------------------------------ model
ZQ = np.array([-1.2247, 0.0, 1.2247]); WQ = np.array([0.2954, 1.1816, 0.2954])        # 3-node Gauss-Hermite
def _zlayers(z0_pix):
    """sech^2 vertical profile via Gauss-Hermite-like nodes rescaled (sech^2 ~ Gaussian of sd 0.8 z0 for the core)."""
    if z0_pix <= 0: return np.array([0.0]), np.array([1.0])
    return ZQ * 0.8 * z0_pix * math.sqrt(2.0), WQ / WQ.sum()

class Model:
    def __init__(self, cube, region, nodes_pix, xc, yc, z0_pix, rms):
        self.c = cube; self.v = cube["v"]; self.dv = cube["dv"]; self.region = region; self.rms = rms
        nv, ny, nx = cube["data"].shape
        # crop to region bounding box + 2 beams of padding (FFT edges)
        pad = int(2 * cube["beam"][0] / cube["pix"]) + 2
        ys, xs = np.nonzero(region.any(0)); vs = np.nonzero(region.any((1, 2)))[0]
        self.y0, self.y1 = max(ys.min() - pad, 0), min(ys.max() + pad + 1, ny)
        self.x0, self.x1 = max(xs.min() - pad, 0), min(xs.max() + pad + 1, nx)
        self.v0, self.v1 = max(vs.min() - 3, 0), min(vs.max() + 4, nv)
        self.d = cube["data"][self.v0:self.v1, self.y0:self.y1, self.x0:self.x1]
        self.reg = region[self.v0:self.v1, self.y0:self.y1, self.x0:self.x1]
        self.vv = self.v[self.v0:self.v1]
        sh = self.d.shape[1:]; self.psh = (sfft.next_fast_len(sh[0], real=True), sfft.next_fast_len(sh[1], real=True))
        self.K = beam_kernel(cube["beam"], cube["pix"], self.psh)
        Y, X = np.mgrid[self.y0:self.y1, self.x0:self.x1]; self.X = X - xc; self.Y = Y - yc
        self.nodes = np.asarray(nodes_pix, float); self.zl, self.zw = _zlayers(z0_pix)
        self.dobs = self.d[self.reg]; self.bap = beam_area_pix(cube["beam"], cube["pix"])
        self.m0 = np.where(self.reg, self.d, 0.0).sum(0) * self.dv            # observed moment 0 in the fit region (Jy/beam km/s)
        self.local_norm = False

    def _geometry(self, pa, inc):
        p = math.radians(pa); ci = max(math.cos(math.radians(inc)), 0.05); si = math.sin(math.radians(inc))
        # receding major axis along PA (east of north); sky x = -RA direction is +pixel x? use pixel frame with east = -x
        xmaj = -self.X * math.sin(p) + self.Y * math.cos(p)          # along receding major axis
        ymin = -self.X * math.cos(p) - self.Y * math.sin(p)
        out = []
        for z, w in zip(self.zl, self.zw):
            yd = (ymin - z * si) / ci; R = np.hypot(xmaj, yd)
            ct = np.where(R > 0, xmaj / np.maximum(R, 1e-9), 0.0); out.append((R, ct, w / ci))
        return out, si

    def basis(self, p):
        """p = (vsys, pa, inc, sig, V_1..V_n).  Returns basis cubes [n, nv, ny, nx] (beam-convolved, Jy/beam per unit A)."""
        vsys, pa, inc, sig = p[:4]; V = np.asarray(p[4:], float); nd = self.nodes; n = nd.size
        geo, si = self._geometry(pa, inc)
        lo = self.vv - self.dv / 2; hi = self.vv + self.dv / 2
        nv = self.vv.size; ny, nx = self.d.shape[1:]
        s2 = math.sqrt(2.0) * max(sig, 0.5)
        Rn = np.r_[0.0, nd]; Vn = np.r_[0.0, V]; redge = nd[-1] + (nd[-1] - (nd[-2] if n > 1 else 0.0))
        P = np.nonzero(np.any([g[0].ravel() < redge for g in geo], axis=0))[0]
        Bp = np.zeros((n, nv, P.size))
        for R, ct, w in geo:
            Rp = R.ravel()[P]; vlos = vsys + np.interp(Rp, Rn, Vn, right=0.0) * si * ct.ravel()[P]
            prof = 0.5 * (special.erf((hi[:, None] - vlos[None]) / s2) - special.erf((lo[:, None] - vlos[None]) / s2)) / self.dv
            T = _tents(Rp, nd) * w                                       # [n, P]
            Bp += T[:, None, :] * prof[None]
        B = np.zeros((n, nv, ny * nx)); B[:, :, P] = Bp
        B = B.reshape((n, nv, ny, nx))
        # spatial convolution; units: A = face-on flux surface density (Jy km/s per pixel^2) -> Jy/pixel/(km/s) -> Jy/beam
        F = sfft.rfft2(B, s=self.psh, axes=(-2, -1), workers=WORKERS) * self.K
        return sfft.irfft2(F, s=self.psh, axes=(-2, -1), workers=WORKERS)[..., :ny, :nx] * self.bap

    def solve_amp(self, B):
        M = B[:, self.reg].T; a, _ = optimize.nnls(M, self.dobs, maxiter=50 * M.shape[1]); return a, M @ a

    def ring_profile(self, p):
        """FM v3 (D4): face-on flux density per node (Jy km/s per pix^2) from the observed moment 0 averaged in annuli of the
        current geometry (mid-plane layer), deprojected by cos i."""
        pa, inc = p[1], p[2]; geo, si = self._geometry(pa, inc); R = geo[len(geo) // 2][0]; nd = self.nodes
        T = _tents(R.ravel(), nd); w = T.sum(1); m = (T * (self.m0.ravel() / self.bap)[None]).sum(1)
        return np.clip(np.where(w > 0, m / np.maximum(w, 1e-12), 0.0), 0, None) * max(math.cos(math.radians(inc)), 0.05)

    def residual(self, p):
        B = self.basis(p)
        if not self.local_norm:
            a, mod = self.solve_amp(B); return (mod - self.dobs) / self.rms, a
        a = self.ring_profile(p); M = np.tensordot(a, B, axes=(0, 0))           # model cube [nv, ny, nx]
        tot = M.sum(0) * self.dv
        with np.errstate(invalid="ignore", divide="ignore"):
            scl = np.where((tot > 0) & (self.m0 > 0), self.m0 / tot, 0.0)
        mod = (M * scl[None])[self.reg]
        return (mod - self.dobs) / self.rms, a

def _tents(R, nd):
    n = nd.size; T = np.zeros((n, R.size))
    for k in range(n):
        left = nd[k - 1] if k > 0 else 0.0; right = nd[k + 1] if k < n - 1 else nd[k] + (nd[k] - left)
        t = np.where(R <= nd[k], (R - left) / max(nd[k] - left, 1e-9), (right - R) / max(right - nd[k], 1e-9))
        if k == 0: t = np.where(R <= nd[0], 1.0, t)
        T[k] = np.clip(t, 0.0, 1.0)
    return T

def fit_cube(cube, prior_i, prior_si, D_Mpc, z0_kpc=0.3, ring_frac=0.5, region_beams=1.0, init=None, fix_i=None, fix_pa=None, local_norm=False):
    """Full FM fit.  Returns dict with geometry, nodes (kpc), V_rot, sigma, amplitudes, Sigma_HI (Msun/pc^2), errors."""
    rms = robust_rms(cube["data"]); mask = make_mask(cube, rms)
    mo = morphology(cube, mask, rms); xc, yc = mo["xc"], mo["yc"]
    pa0, vsys0 = kin_pa(cube, mask, xc, yc)
    pix = cube["pix"]; kpc_per_pix = pix / 206265.0 * D_Mpc * 1e3
    rb = int(round(region_beams * cube["beam"][0] / pix / 2.0))
    region = ndimage.binary_dilation(mask, structure=np.ones((3, 3, 3)), iterations=max(rb, 1))
    # ring nodes: width = ring_frac * bmaj, out to the deprojected mask extent along the major axis
    width = ring_frac * cube["beam"][0] / pix
    foot = mask.any(0); yy, xx = np.nonzero(foot)
    p = math.radians(pa0); ci = max(math.cos(math.radians(prior_i)), 0.2)
    xm = -(xx - xc) * math.sin(p) + (yy - yc) * math.cos(p); ym = (-(xx - xc) * math.cos(p) - (yy - yc) * math.sin(p)) / ci
    rmax = float(np.percentile(np.hypot(xm, ym), 98)) - 0.5 * cube["beam"][0] / pix * 0.5
    n = max(int(rmax / width), 2); nodes = width * (np.arange(n) + 1.0)
    z0_pix = z0_kpc / kpc_per_pix
    M = Model(cube, region, nodes, xc, yc, z0_pix, rms); M.local_norm = local_norm
    vmax0 = max(0.5 * (np.percentile(cube["v"][mask.any((1, 2))], 95) - np.percentile(cube["v"][mask.any((1, 2))], 5)), 10.0)
    sini0 = max(math.sin(math.radians(prior_i)), 0.2)
    V0 = np.clip(np.linspace(0.5, 1.0, n) * vmax0 / sini0, 5, 300) if init is None else np.asarray(init, float)
    i_start = prior_i if fix_i is None else fix_i
    x0 = np.r_[vsys0, pa0, i_start, 8.0, V0]
    lb = np.r_[vsys0 - 30, pa0 - 45, 10.0, 2.0, np.zeros(n)]; ub = np.r_[vsys0 + 30, pa0 + 45, 85.0, 40.0, np.full(n, 400.0)]
    if fix_pa is not None: x0[1] = fix_pa
    free = np.ones(x0.size, bool)
    if fix_i is not None: free[2] = False
    if fix_pa is not None: free[1] = False                 # D2: fixed parameters leave the fit vector (no zero-width bounds)
    corr = math.sqrt(M.bap)                              # correlated noise: residuals per independent beam
    def full(xf):
        x = x0.copy(); x[free] = xf; return x
    def f(xf):
        x = full(xf); r, _ = M.residual(x); r = r / corr
        pri = (x[2] - prior_i) / prior_si if fix_i is None else 0.0
        return np.r_[r, pri]
    xs = np.r_[3, 5, 5, 2, np.full(n, 5.0)]
    sol = optimize.least_squares(f, np.clip(x0, lb + 1e-6, ub - 1e-6)[free], bounds=(lb[free], ub[free]), x_scale=xs[free],
                                 diff_step=1e-3, max_nfev=400)
    errf = np.full(x0.size, 0.0)
    try:
        J = sol.jac; cov = np.linalg.pinv(J.T @ J); s2 = max(float(np.sum(sol.fun ** 2)) / max(sol.fun.size - free.sum(), 1), 1.0)
        errf[free] = np.sqrt(np.clip(np.diag(cov) * s2, 0, None))
    except Exception:
        errf[free] = np.nan
    sol.x = full(sol.x)
    x = sol.x; r, amp = M.residual(x); err = errf
    # Sigma_HI per node: A in Jy km/s per pix^2 face on -> M_HI = 2.356e5 D^2 S  per pix^2 -> Msun/pc^2
    pc2_per_pix2 = (kpc_per_pix * 1e3) ** 2
    sig_hi = amp * 2.356e5 * D_Mpc ** 2 / pc2_per_pix2
    return dict(ok=bool(sol.success), cost=float(sol.cost), nfev=int(sol.nfev), vsys=x[0], pa=x[1] % 360, inc=x[2], sigma=x[3],
                e_inc=float(err[2]), e_sigma=float(err[3]), nodes_kpc=nodes * kpc_per_pix, nodes_pix=nodes,
                vrot=x[4:], e_vrot=err[4:], sig_hi=sig_hi, amp=amp, kpc_per_pix=kpc_per_pix, xc=xc, yc=yc,
                morph=mo, pa0=pa0, prior_i=prior_i, prior_si=prior_si, beam_kpc=cube["beam"][0] / 206265 * D_Mpc * 1e3,
                rms=rms, mask_flux=float(np.where(mask, cube["data"], 0).sum() * cube["dv"] / beam_area_pix(cube["beam"], pix)),
                model_flux=float(np.sum(amp * _ring_area_pix(nodes))))

def _ring_area_pix(nodes):
    """Area weight of each tent node (integral of 2 pi R tent_k(R) dR) in pix^2."""
    n = nodes.size; Rg = np.linspace(0, nodes[-1] * 1.5, 4000); w = np.zeros(n)
    for k in range(n):
        left = nodes[k - 1] if k > 0 else 0.0; right = nodes[k + 1] if k < n - 1 else nodes[k] + (nodes[k] - left)
        t = np.where(Rg <= nodes[k], (Rg - left) / max(nodes[k] - left, 1e-9), (right - Rg) / max(right - nodes[k], 1e-9))
        if k == 0: t = np.where(Rg <= nodes[0], 1.0, t)
        t = np.clip(t, 0, 1); w[k] = np.trapz(2 * np.pi * Rg * t, Rg)
    return w

# ------------------------------------------------------------------------------------------------ pressure support
def asymmetric_drift(R_kpc, sig_hi, sigma):
    """V_A^2 = sigma^2 R / b from an exponential fit ln Sigma = a - R/b over nodes with Sigma > 0 (sigma constant)."""
    ok = sig_hi > 0
    if ok.sum() < 2: return np.zeros_like(R_kpc), float("nan")
    c = np.polyfit(R_kpc[ok], np.log(sig_hi[ok]), 1, w=np.sqrt(sig_hi[ok] / sig_hi[ok].max()))
    b = -1.0 / c[0] if c[0] != 0 else float("inf")
    return sigma ** 2 * R_kpc / b, b

# ------------------------------------------------------------------------------------------------ baryons (thin discs, Hankel)
_K = np.linspace(1e-4, 60.0, 6000)
def disc_gN(R_kpc, Rprof_kpc, Sigma_msun_pc2):
    """In-plane radial acceleration (m/s^2) of a thin axisymmetric disc with surface density Sigma(R) (Msun/pc^2) given
    on Rprof (linear interpolation, zero beyond).  V^2(R) = R int_0^inf k S(k) J1(kR) dk, S(k) = 2 pi G int Sigma J0 r dr."""
    r = np.linspace(0, Rprof_kpc[-1] * 1.0001, 3000); S = np.interp(r, Rprof_kpc, Sigma_msun_pc2, right=0.0)
    Ssi = S * MSUN / (3.0857e16) ** 2; rs = r * KPC
    k = _K / KPC                                             # 1/m, kpc^-1 grid up to 60
    H = np.trapz(Ssi[None] * special.j0(k[:, None] * rs[None]) * rs[None], rs, axis=1) * 2 * np.pi * G
    out = []
    for R in np.atleast_1d(R_kpc):
        v2 = R * KPC * np.trapz(k * H * special.j1(k * R * KPC), k); out.append(v2 / (R * KPC))
    return np.array(out)

def expdisc_gN(R_kpc, M, Rd_kpc):
    y = np.asarray(R_kpc) / (2 * Rd_kpc); S0 = M * MSUN / (2 * np.pi * (Rd_kpc * KPC) ** 2)
    v2 = 4 * np.pi * G * S0 * Rd_kpc * KPC * y * y * (special.i0(y) * special.k0(y) - special.i1(y) * special.k1(y))
    return v2 / (np.asarray(R_kpc) * KPC)

def delta_rows(R_kpc, Vc, gN):
    go = (np.asarray(Vc) * 1e3) ** 2 / (np.asarray(R_kpc) * KPC)
    return {f: np.log10(go / (gN * nu_B(gN / a0))) for f, a0 in A0.items()}, np.log10(go / gN)

# ------------------------------------------------------------------------------------------------ FM v4 (DEPARTURES D4)
def morph_incl(cube, mask, rms, xc, yc, pa, nodes, z0_pix, i_grid=np.arange(10.0, 85.5, 1.0)):
    """Stage A: inclination from the moment-0 map. Model = axisymmetric thick disc with tent Sigma(R) (NNLS), projected,
    beam convolved; chi^2 over the mask footprint dilated by half a beam; returns (i_best, i_err from delta chi^2 = 1 with
    chi^2 divided by the beam area in pixels, Sigma face-on per node at i_best, chi2 curve)."""
    d = cube["data"]; dv = cube["dv"]; bap = beam_area_pix(cube["beam"], cube["pix"])
    m0 = np.where(mask, d, 0.0).sum(0) * dv
    nch = np.maximum(mask.sum(0), 1)
    foot = ndimage.binary_dilation(mask.any(0), iterations=max(int(cube["beam"][0] / cube["pix"] / 2), 1))
    sig = rms * dv * np.sqrt(np.where(mask.any(0), nch, np.median(nch[mask.any(0)])))
    ny, nx = m0.shape; Y, X = np.mgrid[0:ny, 0:nx]; Xc = X - xc; Yc = Y - yc
    psh = (sfft.next_fast_len(ny, real=True), sfft.next_fast_len(nx, real=True)); K = beam_kernel(cube["beam"], cube["pix"], psh)
    zl, zw = _zlayers(z0_pix); p = math.radians(pa)
    xmaj = -Xc * math.sin(p) + Yc * math.cos(p); ymin = -Xc * math.cos(p) - Yc * math.sin(p)
    obs = m0[foot] / bap; s = sig[foot] / bap
    chi, amps = [], []
    for inc in i_grid:
        ci = max(math.cos(math.radians(inc)), 0.05); si = math.sin(math.radians(inc))
        Bs = np.zeros((nodes.size, ny, nx))
        for z, w in zip(zl, zw):
            R = np.hypot(xmaj, (ymin - z * si) / ci); Bs += (_tents(R.ravel(), nodes) * (w / ci)).reshape(nodes.size, ny, nx)
        Bc = sfft.irfft2(sfft.rfft2(Bs, s=psh, axes=(-2, -1)) * K, s=psh, axes=(-2, -1))[..., :ny, :nx]
        A = (Bc[:, foot] / s[None]).T; a, _ = optimize.nnls(A, obs / s, maxiter=50 * nodes.size)
        chi.append(float(np.sum((A @ a - obs / s) ** 2)) / bap); amps.append(a)
    chi = np.array(chi); k = int(np.argmin(chi)); ok = chi <= chi[k] + 1.0
    lo, hi = i_grid[ok].min(), i_grid[ok].max()
    return float(i_grid[k]), float(max((hi - lo) / 2, 1.0)), amps[k], chi

def fit_cube_v4(cube, D_Mpc, z0_kpc=0.3):
    """FM v4: stage A (morphological i from moment 0 with the disc model) then stage B (3-D local-normalised kinematic fit,
    i fixed at stage A, PA / v_sys / sigma / V free, V nodes one beam apart). Sigma_HI from stage A (face-on, NNLS)."""
    rms = robust_rms(cube["data"]); mask = make_mask(cube, rms)
    mo = morphology(cube, mask, rms); xc, yc = mo["xc"], mo["yc"]; pa0, _ = kin_pa(cube, mask, xc, yc)
    pix = cube["pix"]; kpp = pix / 206265.0 * D_Mpc * 1e3; z0_pix = z0_kpc / kpp
    # nodes as in fit_cube with ring_frac = 1 (deprojected with the moment-based i for the extent only)
    width = cube["beam"][0] / pix; foot = mask.any(0); yy, xx = np.nonzero(foot)
    p = math.radians(pa0); ci = max(math.cos(math.radians(mo["inc"])), 0.2)
    xm = -(xx - xc) * math.sin(p) + (yy - yc) * math.cos(p); ym = (-(xx - xc) * math.cos(p) - (yy - yc) * math.sin(p)) / ci
    rmax = float(np.percentile(np.hypot(xm, ym), 98)) - 0.25 * cube["beam"][0] / pix
    nA = max(int(rmax / (width / 2)), 2); nodesA = (width / 2) * (np.arange(nA) + 1.0)   # Sigma nodes every half beam
    iA, eiA, ampA, chiA = morph_incl(cube, mask, rms, xc, yc, pa0, nodesA, z0_pix)
    fit = fit_cube(cube, iA, eiA, D_Mpc, z0_kpc=z0_kpc, ring_frac=1.0, fix_i=iA, local_norm=True)
    # one refinement: stage A again at the kinematic PA, then stage B
    iA2, eiA2, ampA2, chiA2 = morph_incl(cube, mask, rms, xc, yc, fit["pa"], nodesA, z0_pix)
    if abs(iA2 - iA) >= 1.0:
        fit = fit_cube(cube, iA2, eiA2, D_Mpc, z0_kpc=z0_kpc, ring_frac=1.0, fix_i=iA2, local_norm=True)
    iA, eiA, ampA = iA2, eiA2, ampA2
    # V error from the i error: V scales as 1/sin i
    si = math.sin(math.radians(iA)); dsi = abs(math.sin(math.radians(min(iA + eiA, 89))) - math.sin(math.radians(max(iA - eiA, 5)))) / 2
    fit["e_inc"] = eiA; fit["inc"] = iA; fit["e_vrot_incl"] = fit["vrot"] * dsi / si
    fit["prior_i"] = mo["inc"]
    # Sigma_HI on the kinematic nodes from the stage-A profile (interpolated), Msun/pc^2
    sigA = ampA * 2.356e5 * D_Mpc ** 2 / (kpp * 1e3) ** 2
    fit["sig_hi_A_nodes_kpc"] = nodesA * kpp; fit["sig_hi_A"] = sigA
    fit["sig_hi"] = np.interp(fit["nodes_kpc"], nodesA * kpp, sigA)
    fit["model_flux"] = float(np.sum(ampA * _ring_area_pix(nodesA)))
    fit["stageA_chi"] = chiA2
    return fit
