"""FMX1 forward model FM v5 (FROZEN_CRITERIA.md section 2).  Built on RHC1's fm.py (I/O, beam, mask, tents, baryons),
which is imported read-only.  No network.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.

v5a: V nodes every ONE beam major axis; face-on Sigma on its own half-beam tent grid solved by NNLS at every step (keeps the
moment-0 shape); inclination NOT fitted as a point: a grid i = 12..84 step 3, each a full 3-D fit with i fixed (v_sys, PA,
sigma, V free); posterior p(i) ~ sin i exp(-(chi2 - min)/2) with chi2 divided by the beam area in pixels.
VERSION selects v5a / v5b / v5c (v5b, v5c defined only by committed DEPARTURES)."""
import math, os, sys, warnings
import numpy as np
from scipy import ndimage, optimize, special, fft as sfft
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RHC1 = os.path.join(REPO, "closure_2026_12_09", "RHC1_resolved_hud_kinematics")
sys.path.insert(0, RHC1)
import fm                                                   # RHC1, read-only
warnings.filterwarnings("ignore", message=".*encountered in matmul")

VERSION = os.environ.get("FM5", "v5a")
I_GRID = np.arange(12.0, 84.1, 3.0)
A0 = fm.A0

def _vcurve(R, vnodes, V):
    """Rotation curve at radii R (pix): linear between V nodes, V(0) = 0, flat beyond the last node."""
    return np.interp(R, np.r_[0.0, vnodes], np.r_[0.0, V])

class Model5(fm.Model):
    def __init__(self, cube, region, snodes, vnodes, xc, yc, z0_pix, rms):
        super().__init__(cube, region, snodes, xc, yc, z0_pix, rms)
        self.vnodes = np.asarray(vnodes, float)

    def basis(self, p):
        vsys, pa, inc, sig = p[:4]; V = np.asarray(p[4:], float); nd = self.nodes; n = nd.size
        geo, si = self._geometry(pa, inc)
        lo = self.vv - self.dv / 2; hi = self.vv + self.dv / 2
        nv = self.vv.size; ny, nx = self.d.shape[1:]
        s2 = math.sqrt(2.0) * max(sig, 0.5)
        redge = nd[-1] + (nd[-1] - (nd[-2] if n > 1 else 0.0))
        P = np.nonzero(np.any([g[0].ravel() < redge for g in geo], axis=0))[0]
        Bp = np.zeros((n, nv, P.size))
        for R, ct, w in geo:
            Rp = R.ravel()[P]; vlos = vsys + _vcurve(Rp, self.vnodes, V) * si * ct.ravel()[P]
            prof = 0.5 * (special.erf((hi[:, None] - vlos[None]) / s2) - special.erf((lo[:, None] - vlos[None]) / s2)) / self.dv
            T = fm._tents(Rp, nd) * w
            Bp += T[:, None, :] * prof[None]
        B = np.zeros((n, nv, ny * nx)); B[:, :, P] = Bp
        B = B.reshape((n, nv, ny, nx))
        F = sfft.rfft2(B, s=self.psh, axes=(-2, -1), workers=fm.WORKERS) * self.K
        return sfft.irfft2(F, s=self.psh, axes=(-2, -1), workers=fm.WORKERS)[..., :ny, :nx] * self.bap

def setup(cube):
    """Mask, centre, kinematic PA, v_sys, fit region and the two node grids (pix), fixed for every grid i."""
    rms = fm.robust_rms(cube["data"]); mask = fm.make_mask(cube, rms)
    mo = fm.morphology(cube, mask, rms); xc, yc = mo["xc"], mo["yc"]
    pa0, vsys0 = fm.kin_pa(cube, mask, xc, yc)
    pix = cube["pix"]; bm = cube["beam"][0] / pix
    rb = int(round(cube["beam"][0] / pix / 2.0))
    region = ndimage.binary_dilation(mask, structure=np.ones((3, 3, 3)), iterations=max(rb, 1))
    foot = mask.any(0); yy, xx = np.nonzero(foot); p = math.radians(pa0)
    xm = -(xx - xc) * math.sin(p) + (yy - yc) * math.cos(p)
    rmax = float(np.percentile(np.abs(xm), 98)) - 0.25 * bm                 # major-axis extent: independent of i
    nv_ = max(int(rmax / bm), 2); vnodes = bm * (np.arange(nv_) + 1.0)
    ns = max(int(rmax / (0.5 * bm)), 3); snodes = 0.5 * bm * (np.arange(ns) + 1.0)
    vax = cube["v"][mask.any((1, 2))]
    w20 = max(0.5 * (np.percentile(vax, 95) - np.percentile(vax, 5)), 10.0)
    mask_flux = float(np.where(mask, cube["data"], 0).sum() * cube["dv"] / fm.beam_area_pix(cube["beam"], pix))
    return dict(rms=rms, mask=mask, mo=mo, xc=xc, yc=yc, pa0=pa0, vsys0=vsys0, region=region, vnodes=vnodes, snodes=snodes,
                w20=w20, mask_flux=mask_flux, rmax_pix=rmax)

def fit_fixed_i(M, S, inc, x_init=None):
    """3-D fit at fixed inclination: free v_sys, PA, sigma, V nodes; Sigma by NNLS.  Returns dict."""
    m = S["vnodes"].size; si = max(math.sin(math.radians(inc)), 0.1)
    V0 = np.clip(np.linspace(0.6, 1.0, m) * S["w20"] / si, 3, 400)
    x0 = np.r_[S["vsys0"], S["pa0"], 8.0, V0] if x_init is None else np.asarray(x_init, float).copy()
    lb = np.r_[S["vsys0"] - 30, S["pa0"] - 45, 2.0, np.zeros(m)]; ub = np.r_[S["vsys0"] + 30, S["pa0"] + 45, 40.0, np.full(m, 450.0)]
    x0 = np.clip(x0, lb + 1e-6, ub - 1e-6)
    corr = math.sqrt(M.bap)
    def full(x): return np.r_[x[0], x[1], inc, x[2], x[3:]]
    def f(x): r, _ = M.residual(full(x)); return r / corr
    sol = optimize.least_squares(f, x0, bounds=(lb, ub), x_scale=np.r_[3, 5, 2, np.full(m, 5.0)], diff_step=1e-3, max_nfev=300)
    r, amp = M.residual(full(sol.x)); chi2 = float(np.sum(r ** 2)) / M.bap
    try:
        J = sol.jac; cov = np.linalg.pinv(J.T @ J); s2 = max(float(np.sum(sol.fun ** 2)) / max(sol.fun.size - sol.x.size, 1), 1.0)
        err = np.sqrt(np.clip(np.diag(cov) * s2, 0, None))
    except Exception:
        err = np.full(sol.x.size, np.nan)
    return dict(inc=inc, ok=bool(sol.success), chi2=chi2, x=sol.x, err=err, vsys=sol.x[0], pa=sol.x[1] % 360, sigma=sol.x[2],
                vrot=sol.x[3:].copy(), e_vrot=err[3:], amp=amp)

def fit_cube5(cube, D_Mpc, z0_kpc=0.3, i_grid=I_GRID):
    S = setup(cube); pix = cube["pix"]; kpp = pix / 206265.0 * D_Mpc * 1e3
    M = Model5(cube, S["region"], S["snodes"], S["vnodes"], S["xc"], S["yc"], z0_kpc / kpp, S["rms"])
    fits = []; prev = None
    for inc in sorted(i_grid, reverse=True):                               # warm start: V scaled by sin ratio
        xi = None
        if prev is not None:
            xi = prev["x"].copy(); xi[3:] = xi[3:] * math.sin(math.radians(prev["inc"])) / math.sin(math.radians(inc))
        a = fit_fixed_i(M, S, inc, xi); b = fit_fixed_i(M, S, inc, None)    # two starts, keep the better
        fb = a if a["chi2"] <= b["chi2"] else b; fits.append(fb); prev = fb
    fits = sorted(fits, key=lambda q: q["inc"])
    chi = np.array([q["chi2"] for q in fits]); ig = np.array([q["inc"] for q in fits])
    w = np.sin(np.radians(ig)) * np.exp(-(chi - chi.min()) / 2.0); w = w / w.sum()
    k = int(np.argmax(w))
    pc2 = (kpp * 1e3) ** 2
    for q in fits:
        q["sig_hi"] = q["amp"] * 2.356e5 * D_Mpc ** 2 / pc2
        q["model_flux"] = float(np.sum(q["amp"] * fm._ring_area_pix(S["snodes"])))
    return dict(S=S, fits=fits, w=w, i_grid=ig, chi2=chi, mode=k, kpp=kpp, D=D_Mpc,
                vnodes_kpc=S["vnodes"] * kpp, snodes_kpc=S["snodes"] * kpp, snodes_pix=S["snodes"],
                beam_kpc=cube["beam"][0] / 206265 * D_Mpc * 1e3, mask_flux=S["mask_flux"])

def wquant(x, w, q):
    o = np.argsort(x); x = np.asarray(x)[o]; c = np.cumsum(np.asarray(w)[o]); c = c / c[-1]
    return float(np.interp(q, c - 0.5 * np.asarray(w)[o] / np.sum(w), x))

def analyse_one(F, q, Mst, Rd, a0s=A0):
    """Delta for one grid fit q (dict) of the fit set F."""
    R = F["vnodes_kpc"]; Rs = F["snodes_kpc"]
    ok = q["sig_hi"] > 0
    if ok.sum() >= 2:
        c = np.polyfit(Rs[ok], np.log(q["sig_hi"][ok]), 1, w=np.sqrt(q["sig_hi"][ok] / q["sig_hi"][ok].max()))
        b = -1.0 / c[0] if c[0] < 0 else float("inf")
    else:
        b = float("inf")
    VA2 = q["sigma"] ** 2 * R / b if np.isfinite(b) else np.zeros_like(R)
    Vc = np.sqrt(np.clip(q["vrot"] ** 2 + VA2, 1e-6, None))
    Sg = fm.HE * q["sig_hi"]
    gN = fm.expdisc_gN(R, Mst, Rd) + fm.disc_gN(R, np.r_[0.0, Rs], np.r_[Sg[0], Sg])
    go = (Vc * 1e3) ** 2 / (R * fm.KPC)
    sel = (R >= R[-1] / 2) & (R >= F["beam_kpc"])
    if not sel.any(): sel = R == R[-1]
    D = {f: float(np.mean(np.log10(go / (gN * fm.nu_B(gN / a0)))[sel])) for f, a0 in a0s.items()}
    return dict(Vc=Vc, gN=gN, go=go, b=b, sel=sel, Delta=D, DeltaN=float(np.mean(np.log10(go / gN)[sel])))

def analyse(F, Mst, Rd, a0s=A0):
    """Posterior over the grid: per-fit Delta, then weighted median and 16-84 %."""
    rows = [analyse_one(F, q, Mst, Rd, a0s) for q in F["fits"]]; w = F["w"]
    out = dict(rows=rows)
    for f in a0s:
        d = np.array([r["Delta"][f] for r in rows])
        out[f] = dict(med=wquant(d, w, 0.5), lo=wquant(d, w, 0.16), hi=wquant(d, w, 0.84), mode=float(d[F["mode"]]))
    dn = np.array([r["DeltaN"] for r in rows]); out["DeltaN"] = wquant(dn, w, 0.5)
    Vc = np.array([r["Vc"] for r in rows]); out["Vc_med"] = np.array([wquant(Vc[:, j], w, 0.5) for j in range(Vc.shape[1])])
    out["Vc_lo"] = np.array([wquant(Vc[:, j], w, 0.16) for j in range(Vc.shape[1])])
    out["Vc_hi"] = np.array([wquant(Vc[:, j], w, 0.84) for j in range(Vc.shape[1])])
    ig = F["i_grid"]; out["i_med"] = wquant(ig, w, 0.5); out["i_lo"] = wquant(ig, w, 0.16); out["i_hi"] = wquant(ig, w, 0.84)
    out["i_mode"] = float(ig[F["mode"]])
    return out

def quality(F):
    q = F["fits"][F["mode"]]; why = []
    if not q["ok"]: why.append("mode fit not converged")
    if F["vnodes_kpc"].size < 2: why.append("fewer than 2 V nodes")
    if F["vnodes_kpc"][-1] < 1.5 * F["beam_kpc"]: why.append(f"R_last {F['vnodes_kpc'][-1]:.1f} < 1.5 beams {1.5 * F['beam_kpc']:.1f}")
    if q["sigma"] <= 2.01 or q["sigma"] >= 39.9: why.append(f"sigma at bound {q['sigma']:.1f}")
    r = q["model_flux"] / max(F["mask_flux"], 1e-12)
    if not 0.6 <= r <= 1.4: why.append(f"model/mask flux {r:.2f}")
    return why
