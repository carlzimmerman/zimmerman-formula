"""RHC1 K1 mock cubes: an independent generator (Monte Carlo HI clouds, not FM's tent-basis code) of law-obeying discs.
Spec: FROZEN_CRITERIA.md section 5 (K1).  The planted V_c is form B canonical on the planted thin-disc baryons, so the
true Delta is 0 at every radius.  Clouds: exponential gas disc (scale R_g), sech^2 thickness z0_true, isotropic Gaussian
dispersion sigma, rotation V_rot = sqrt(V_c^2 - V_A^2) with V_A^2 = sigma^2 R / R_g (the exact drift term for this disc).
Sky projection, channel binning, beam convolution and beam-correlated noise at the borrowed cube's rms.  No network."""
import math
import numpy as np
from scipy import ndimage
import fm

def planted_vc(R_kpc, Mst, Rd, Mgas, Rg, a0):
    gN = fm.expdisc_gN(R_kpc, Mst, Rd) + fm.expdisc_gN(R_kpc, Mgas, Rg)
    return np.sqrt(gN * fm.nu_B(gN / a0) * R_kpc * fm.KPC) / 1e3, gN

def make_mock(rng, template, D_Mpc, Mst, Rd, MHI, Rg, inc, pa, sigma, z0_kpc, vsys, rms, ncloud=2_000_000, rmax_g=4.0):
    """template: a loaded cube dict (beam, pix, v grid, shape) whose observing set-up the mock borrows."""
    nv, ny, nx = template["data"].shape; pix = template["pix"]; v = template["v"]; dv = template["dv"]
    kpp = pix / 206265.0 * D_Mpc * 1e3
    # radii from an exponential surface density, truncated at rmax_g * Rg (gamma(2) sampling)
    R = rng.gamma(2.0, Rg, ncloud); R = R[R < rmax_g * Rg]; n = R.size
    th = rng.uniform(0, 2 * np.pi, n); z = np.arctanh(rng.uniform(-1, 1, n)) * z0_kpc   # sech^2 sampling
    Rgrid = np.linspace(0.01, rmax_g * Rg, 400)
    Vc, _ = planted_vc(Rgrid, Mst, Rd, HE_MASS(MHI), Rg, fm.A0["canonical"])
    VA2 = sigma ** 2 * Rgrid / Rg; Vrot = np.sqrt(np.clip(Vc ** 2 - VA2, 0, None)); Vr = np.interp(R, Rgrid, Vrot)
    xd, yd = R * np.cos(th), R * np.sin(th)
    vz = rng.normal(0, sigma, n); vxr = rng.normal(0, sigma, n); vyr = rng.normal(0, sigma, n)
    vx = -Vr * np.sin(th) + vxr; vy = Vr * np.cos(th) + vyr
    i = math.radians(inc); p = math.radians(pa)
    # sky frame: xmaj along receding major axis, ymin perpendicular; line of sight velocity
    xmaj = xd; ymin = yd * math.cos(i) + z * math.sin(i)
    vlos = vsys + vy * math.sin(i) + vz * math.cos(i)          # +xd (receding major axis) moves with vy = +V
    X = -xmaj * math.sin(p) - ymin * math.cos(p); Y = xmaj * math.cos(p) - ymin * math.sin(p)
    xc, yc = nx / 2.0, ny / 2.0
    px = X / kpp + xc; py = Y / kpp + yc
    flux_tot = MHI / (2.356e5 * D_Mpc ** 2)                       # Jy km/s
    edges_v = np.r_[v - dv / 2, v[-1] + dv / 2]
    H, _ = np.histogramdd(np.c_[vlos, py, px], bins=(edges_v, np.arange(ny + 1) - 0.5, np.arange(nx + 1) - 0.5))
    cube = H * (flux_tot / n) / dv                                 # Jy per pixel per channel (flux density)
    K = fm.beam_kernel(template["beam"], pix, (ny, nx)); bap = fm.beam_area_pix(template["beam"], pix)
    sm = np.fft.irfft2(np.fft.rfft2(cube, axes=(-2, -1)) * K, s=(ny, nx), axes=(-2, -1)) * bap
    noise = rng.normal(0, 1, (nv, ny, nx))
    noise = np.fft.irfft2(np.fft.rfft2(noise, axes=(-2, -1)) * K, s=(ny, nx), axes=(-2, -1))
    noise *= rms / noise.std()
    out = dict(template); out["data"] = sm + noise
    return out

def HE_MASS(MHI): return 1.33 * MHI
