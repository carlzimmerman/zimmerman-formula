"""TLT1 mock cubes: FMX1's committed mock5.py (5b0f361472) copied verbatim (RHC1's cloud generator with the truncated-disc
truth, FMX1 D1(a)); the only change is the import: RHC1's fm.py directly instead of via fm5.  No network.
Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_09", "RHC1_resolved_hud_kinematics"))
import fm

def trunc_sigma(Mgas, Rg, Rt):
    x = Rt / Rg; f = 1.0 - (1.0 + x) * math.exp(-x)
    r = np.linspace(0.0, Rt, 600); S = Mgas / (2 * np.pi * (Rg * 1e3) ** 2 * f) * np.exp(-r / Rg)   # Msun/pc^2
    return r, S

def planted_vc(R_kpc, Mst, Rd, Mgas, Rg, Rt, a0, dlt=0.0):
    r, S = trunc_sigma(Mgas, Rg, Rt)
    gN = fm.expdisc_gN(R_kpc, Mst, Rd) + fm.disc_gN(R_kpc, r, S)
    g = gN * fm.nu_B(gN / a0) * 10 ** dlt
    return np.sqrt(g * R_kpc * fm.KPC) / 1e3, gN

def make_mock(rng, template, D_Mpc, Mst, Rd, MHI, Rg, Rt, inc, pa, sigma, z0_kpc, vsys, rms, dlt=0.0, ncloud=2_000_000):
    nv, ny, nx = template["data"].shape; pix = template["pix"]; v = template["v"]; dv = template["dv"]
    kpp = pix / 206265.0 * D_Mpc * 1e3
    R = rng.gamma(2.0, Rg, ncloud); R = R[R < Rt]; n = R.size
    th = rng.uniform(0, 2 * np.pi, n); z = np.arctanh(rng.uniform(-1, 1, n)) * z0_kpc
    Rgrid = np.linspace(0.02, Rt, 300)
    Vc, _ = planted_vc(Rgrid, Mst, Rd, 1.33 * MHI, Rg, Rt, fm.A0["canonical"], dlt)
    VA2 = sigma ** 2 * Rgrid / Rg; Vrot = np.sqrt(np.clip(Vc ** 2 - VA2, 0, None)); Vr = np.interp(R, Rgrid, Vrot)
    xd, yd = R * np.cos(th), R * np.sin(th)
    vz = rng.normal(0, sigma, n); vxr = rng.normal(0, sigma, n); vyr = rng.normal(0, sigma, n)
    vx = -Vr * np.sin(th) + vxr; vy = Vr * np.cos(th) + vyr
    i = math.radians(inc); p = math.radians(pa)
    xmaj = xd; ymin = yd * math.cos(i) + z * math.sin(i)
    vlos = vsys + vy * math.sin(i) + vz * math.cos(i)
    X = -xmaj * math.sin(p) - ymin * math.cos(p); Y = xmaj * math.cos(p) - ymin * math.sin(p)
    xc, yc = nx / 2.0, ny / 2.0
    px = X / kpp + xc; py = Y / kpp + yc
    flux_tot = MHI / (2.356e5 * D_Mpc ** 2)
    edges_v = np.r_[v - dv / 2, v[-1] + dv / 2]
    H, _ = np.histogramdd(np.c_[vlos, py, px], bins=(edges_v, np.arange(ny + 1) - 0.5, np.arange(nx + 1) - 0.5))
    cube = H * (flux_tot / n) / dv
    K = fm.beam_kernel(template["beam"], pix, (ny, nx)); bap = fm.beam_area_pix(template["beam"], pix)
    sm = np.fft.irfft2(np.fft.rfft2(cube, axes=(-2, -1)) * K, s=(ny, nx), axes=(-2, -1)) * bap
    noise = rng.normal(0, 1, (nv, ny, nx))
    noise = np.fft.irfft2(np.fft.rfft2(noise, axes=(-2, -1)) * K, s=(ny, nx), axes=(-2, -1))
    noise *= rms / noise.std()
    out = dict(template); out["data"] = sm + noise
    return out
