"""SPS3 second program: halo-model ratio R(k,z) = P_lens / P_mm for SPS1's splashy model.

Own code, written from FROZEN_CRITERIA.md section 1 only.
Usage: python3 -I r2_halomodel.py [--zero-extra] [--calm-inside] [--a0 canonical|alt|<value>] [--out name]
Writes an npz with k [1/Mpc], z, R[z,k].
"""
import sys, os, json
import numpy as np
from scipy.special import sici
from colossus.cosmology import cosmology
from colossus.halo import splashback, concentration, mass_so
from colossus.lss import bias, mass_function

G = 6.67430e-11
MSUN = 1.98841e30
KPC = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H = 0.6736

cosmo = cosmology.setCosmology("planck18", params={"H0": 67.36})


def smoothstep(t):
    t = np.clip(t, 0.0, 1.0)
    return 3 * t**2 - 2 * t**3


def solve_x(S, y):
    """A(S,x) x = y with A = 1 - S/(1+x)."""
    b = 1.0 - S - y
    return 0.5 * (-b + np.sqrt(b * b + 4.0 * y))


def nfw_mass_frac(r, rs, c):
    """M_NFW(<r)/M200m, NFW normalised to M at R200m = c rs (not truncated)."""
    m = lambda x: np.log1p(x) - x / (1.0 + x)
    return m(r / rs) / m(c)


def nfw_u(k, rs, c):
    """Fourier transform of NFW truncated at c rs, normalised to 1 at k->0. k, rs same comoving units."""
    kr = np.outer(rs, k)  # (nM, nk)
    cc = c[:, None]
    si1, ci1 = sici((1 + cc) * kr)
    si0, ci0 = sici(kr)
    mc = np.log1p(cc) - cc / (1 + cc)
    u = (np.sin(kr) * (si1 - si0) - np.sin(cc * kr) / ((1 + cc) * kr) + np.cos(kr) * (ci1 - ci0)) / mc
    return u


def phantom(Mh, z, a0, w_frac=0.5, rout_frac=2.0, calm_inside=False, zero=False, nr=400):
    """For host masses Mh [Msun/h] at z: returns dM_tot [Msun/h], r grid (physical kpc/h) and dM(r) for the
    phantom on [r_sp, r_out], plus r_sp, R200m, c."""
    c = concentration.concentration(Mh, "200m", z, model="diemer19")
    R200 = mass_so.M_to_R(Mh, z, "200m")  # physical kpc/h
    rsp, msp, mask = splashback.splashbackRadius(z, "200m", M=Mh, c=c, model="more15", statistic="mean")
    if not np.all(mask):
        raise RuntimeError("more15 masked some masses")
    rs = R200 / c
    out = []
    for i in range(len(Mh)):
        rsp_i = rsp[i]
        r_lo = 1e-3 * rsp_i if calm_inside else rsp_i
        r = np.linspace(r_lo, rout_frac * rsp_i, nr) if not calm_inside else np.geomspace(r_lo, rout_frac * rsp_i, nr)
        if calm_inside:
            S = np.ones_like(r)
            S = np.where(r <= rsp_i, 1.0, np.maximum(1.0, smoothstep((r - rsp_i) / (w_frac * rsp_i))))
        else:
            S = smoothstep((r - rsp_i) / (w_frac * rsp_i))
        MN = Mh[i] * nfw_mass_frac(np.minimum(r, rsp_i), rs[i], c[i])  # Msun/h
        r_m = r * KPC / H
        y = G * (MN / H * MSUN) / (r_m**2 * a0)
        x = solve_x(S, y)
        Mlens = r_m**2 * a0 * x / G * H / MSUN  # Msun/h
        dM = Mlens - MN
        if zero:
            dM = np.zeros_like(dM)
        out.append((r, dM))
    return out, rsp, R200, c


def u_phantom(k_com, z, r, dM):
    """Normalised FT of phantom density whose enclosed mass is dM(r) on grid r (physical kpc/h).
    k_com in h/Mpc comoving. Returns (dM_tot, u(k))."""
    tot = dM[-1]
    if tot == 0.0:
        return 0.0, np.zeros_like(k_com)
    # include any mass already enclosed at the first grid point as a delta shell there (zero for headline)
    dens = np.gradient(dM, r)  # dM/dr
    rc = r * (1 + z) / 1000.0  # comoving Mpc/h
    kr = np.outer(k_com, rc)
    sinc = np.sinc(kr / np.pi)
    u = np.trapz(dens[None, :] * sinc, r, axis=1)
    u += dM[0] * sinc[:, 0]
    return tot, u / tot


def R_of_kz(z, a0, k_h, Mmin_msun=1e13, zero=False, calm_inside=False, w_frac=0.5, rout_frac=2.0, return_parts=False):
    lnM = np.linspace(np.log(1e8), np.log(1e16), 241)
    M = np.exp(lnM)
    dlnM = lnM[1] - lnM[0]
    rho = cosmo.rho_m(0.0) * 1e9  # Msun h^2 / Mpc^3 comoving
    dndlnM = mass_function.massFunction(M, z, mdef="200m", model="tinker08", q_out="dndlnM")
    b = bias.haloBias(M, z, "200m", model="tinker10")
    c = concentration.concentration(M, "200m", z, model="diemer19")
    R200c = mass_so.M_to_R(M, z, "200m") * (1 + z) / 1000.0  # comoving Mpc/h
    um = nfw_u(k_h, R200c / c, c)  # (nM, nk)
    Plin = cosmo.matterPowerSpectrum(k_h, z)
    wts = np.full_like(M, dlnM)
    wts[0] *= 0.5
    wts[-1] *= 0.5
    # matter
    Wm = M[:, None] * um / rho
    I1m = np.sum((wts * dndlnM)[:, None] * Wm**2, axis=0)
    Ibm = np.sum((wts * dndlnM * b)[:, None] * Wm, axis=0)
    Ib0 = np.sum(wts * dndlnM * b * M / rho)
    lowfix = 1.0 - Ib0  # missing low-mass part, matter only, u = 1
    Pmm = I1m + Plin * (Ibm + lowfix) ** 2
    # extra round hosts
    host = M >= Mmin_msun * H
    Wx = np.zeros_like(Wm)
    if np.any(host) and not zero:
        prof, rsp, R200, cc = phantom(M[host], z, a0, w_frac=w_frac, rout_frac=rout_frac, calm_inside=calm_inside)
        idx = np.where(host)[0]
        for j, (r, dM) in enumerate(prof):
            tot, ux = u_phantom(k_h, z, r, dM)
            Wx[idx[j]] = tot * ux / rho
    Wl = Wm + Wx
    I1l = np.sum((wts * dndlnM)[:, None] * Wl**2, axis=0)
    Ibl = np.sum((wts * dndlnM * b)[:, None] * Wl, axis=0)
    Pll = I1l + Plin * (Ibl + lowfix) ** 2
    R = Pll / Pmm
    if return_parts:
        return R, Pmm, Plin, lowfix
    return R


def main():
    args = sys.argv[1:]
    zero = "--zero-extra" in args
    calm = "--calm-inside" in args
    a0name = "canonical"
    if "--a0" in args:
        a0name = args[args.index("--a0") + 1]
    a0 = A0.get(a0name, None) or float(a0name)
    out = args[args.index("--out") + 1] if "--out" in args else f"r2_R_{a0name}{'_zero_extra' if zero else ''}{'_calm_inside' if calm else ''}.npz"
    k = np.geomspace(1e-4, 200.0, 300)  # 1/Mpc
    k_h = k / H
    zs = np.round(np.arange(0.0, 3.5001, 0.1), 3)
    zs[0] = 0.001
    Rz = np.array([R_of_kz(z, a0, k_h, zero=zero, calm_inside=calm) for z in zs])
    here = os.path.dirname(os.path.abspath(__file__))
    np.savez(os.path.join(here, out), k=k, z=zs, R=Rz, a0=a0)
    i3 = np.argmin(abs(zs - 0.3))
    print(out, "max |R-1| =", np.max(abs(Rz - 1)))
    for kk in [0.1, 0.3, 1, 3]:
        print(f"  z=0.3 k={kk}/Mpc R={np.interp(np.log(kk), np.log(k), Rz[i3]):.5f}")


if __name__ == "__main__":
    main()
