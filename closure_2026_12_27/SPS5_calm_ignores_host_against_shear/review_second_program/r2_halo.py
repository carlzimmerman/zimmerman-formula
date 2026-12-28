"""SPS5 blind second program: halo model for R(k,z) = P_lens / P_mm.

Written from scratch from FROZEN_CRITERIA.md section 1 and SPS4 RESULT.md section 2 only.
Units: masses in Msun, lengths in Mpc (physical for the host's pull, comoving for the halo model),
k in 1/Mpc comoving. Calm cold dark energy outside a host's splashback radius; lensing reads
Newton of ordinary + stirred + calm mass (no slip).
"""
import os
import numpy as np
from scipy.special import sici
from colossus.cosmology import cosmology
from colossus.halo import concentration, splashback, mass_so
from colossus.lss import mass_function, bias as cbias

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'cache_r2')

H = 0.6736
OMBH2, OMCH2, MNU, NS = 0.02237, 0.1200, 0.06, 0.965
OMNUH2 = MNU / 93.14
OM0 = (OMBH2 + OMCH2 + OMNUH2) / H**2
SIGMA8_HM = 0.811
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FB = 1.0 / 6.41
MMIN_HOST = 1e13          # Msun (M200m)

G_SI = 6.67430e-11
MSUN = 1.98847e30
MPC = 3.0856775814913673e22

_cos = None
_trapz = getattr(np, "trapezoid", None) or np.trapz


def cosmo():
    global _cos
    if _cos is None:
        _cos = cosmology.setCosmology('r2_sps5', flat=True, H0=100 * H, Om0=OM0,
                                      Ob0=OMBH2 / H**2, sigma8=SIGMA8_HM, ns=NS)
    return _cos


def hfun(y, a0):
    return 0.5 * (np.sqrt(y * y + 4 * a0 * y) - y)


def solve_q(yb, S, gamma, a0):
    """q^2/(a0-q) + gamma (1-S) q = yb, root in [0, a0). LHS is increasing in q."""
    yb = np.asarray(yb, float)
    S = np.broadcast_to(S, yb.shape)
    if gamma == 0:
        return hfun(yb, a0)
    lo = np.zeros_like(yb)
    hi = np.minimum(hfun(yb, a0), a0 * (1 - 1e-15))  # gamma term >= 0 => root <= h(yb)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = mid**2 / (a0 - mid) + gamma * (1 - S) * mid - yb
        lo = np.where(f < 0, mid, lo)
        hi = np.where(f >= 0, mid, hi)
    return 0.5 * (lo + hi)


def smoothstep(r, rsp, w):
    t = np.clip((r - rsp) / w, 0, 1)
    return 3 * t**2 - 2 * t**3


def mnfw(x):
    return np.log1p(x) - x / (1 + x)


def calm_mass_profile(M, c, R200_phys, rsp_phys, a0, gamma, nr=400, rout_fac=2.0, wfac=0.5,
                      fb=FB, point=False, step=False):
    """Return physical radii r (Mpc) in [rsp, rout] and calm mass M_k(<r) (Msun).
    M: M200m in Msun; c: concentration; R200_phys, rsp_phys in physical Mpc."""
    r = np.linspace(rsp_phys, rout_fac * rsp_phys, nr)
    rs = R200_phys / c
    if point:
        MN = np.full_like(r, M)
    else:
        MN = M * mnfw(np.minimum(r, rsp_phys) / rs) / mnfw(c)
    yb = G_SI * fb * MN * MSUN / (r * MPC)**2
    S = np.ones_like(r) if step else smoothstep(r, rsp_phys, wfac * rsp_phys)
    q = solve_q(yb, S, gamma, a0)
    Mk = (r * MPC)**2 * S * q / G_SI / MSUN
    return r, Mk


def nfw_uk(k, rs, c):
    """Fourier transform of NFW truncated at c*rs, normalised to 1 at k=0. k, rs comoving.
    k shape (nk,), rs, c shape (nm,) -> (nm, nk)"""
    x = np.outer(rs, k)
    cc = c[:, None]
    si1, ci1 = sici(x * (1 + cc))
    si0, ci0 = sici(x)
    u = (np.sin(x) * (si1 - si0) - np.sin(cc * x) / (x * (1 + cc)) + np.cos(x) * (ci1 - ci0))
    return u / mnfw(c)[:, None]


def R_table(a0, gamma, zgrid, kgrid, zero_extra=False, lgM=(8.0, 16.0), nm=241, xfac=1.0, fb=FB):
    """R(k,z) on zgrid x kgrid (k comoving 1/Mpc). Returns R (nz, nk) and diagnostics."""
    cs = cosmo()
    lgMh = np.linspace(lgM[0], lgM[1], nm)
    Mh = 10**lgMh               # Msun/h
    M = Mh / H                  # Msun
    dlnM = np.log(10) * (lgMh[1] - lgMh[0])
    R = np.ones((len(zgrid), len(kgrid)))
    diag = []
    rho_m = cs.rho_m(0) * 1e9 * H**2   # Msun / Mpc^3 comoving
    for iz, z in enumerate(zgrid):
        n = mass_function.massFunction(Mh, z, mdef='200m', model='tinker08', q_out='dndlnM') * H**3
        b = cbias.haloBias(Mh, z, '200m', model='tinker10')
        c = concentration.concentration(Mh, '200m', z, model='diemer19')
        R200p = mass_so.M_to_R(Mh, z, '200m') / 1e3 / H      # physical Mpc
        R200c = R200p * (1 + z)
        rs_c = R200c / c
        u = nfw_uk(kgrid, rs_c, c)
        Wm = (M / rho_m)[:, None] * u
        host = M >= MMIN_HOST
        X = np.zeros_like(M)
        ux = np.zeros_like(u)
        if not zero_extra:
            rsp = splashback.splashbackRadius(z, '200m', M=Mh[host], model='more15',
                                              statistic='mean')[0] / 1e3 / H  # physical Mpc
            for j, i in enumerate(np.where(host)[0]):
                r, Mk = calm_mass_profile(M[i], c[i], R200p[i], rsp[j], a0, gamma, fb=fb)
                Mk = xfac * Mk
                X[i] = Mk[-1]
                if X[i] <= 0:
                    continue
                dX = np.gradient(Mk, r)
                rc = r * (1 + z)
                kr = np.outer(kgrid, rc)
                sinc = np.sinc(kr / np.pi)
                ux[i] = _trapz(dX[None, :] * sinc, r, axis=1) / X[i]
        Wx = (X / rho_m)[:, None] * ux
        Wl = Wm + Wx
        P1mm = np.sum(n[:, None] * Wm**2, axis=0) * dlnM
        P1l = np.sum(n[:, None] * Wl**2, axis=0) * dlnM
        norm = 1.0 - np.sum(n * b * M / rho_m) * dlnM
        Imm = np.sum((n * b)[:, None] * Wm, axis=0) * dlnM + norm
        Il = Imm + np.sum((n * b)[:, None] * Wx, axis=0) * dlnM
        Plin = cs.matterPowerSpectrum(kgrid / H, z) / H**3
        R[iz] = (P1l + Plin * Il**2) / (P1mm + Plin * Imm**2)
        rho_x = np.sum(n * X) * dlnM
        f_host = np.sum((n * M)[host]) * dlnM / rho_m
        diag.append(dict(z=float(z), calm_shell_over_rho_m=float(rho_x / rho_m),
                         host_mass_share=float(f_host), mass_norm_missing=float(norm)))
    return R, diag


def k3_check():
    """FROZEN K3: point host, step S, a0 = 1.2e-10: M_eff(<2 r_sp)/M."""
    out = {}
    for (M, rsp) in [(1e14, 1.2), (1e15, 2.0)]:
        for gname, gamma in [('a1', 0.0), ('a3_eps0.01', 101.0), ('a3_eps0.1', 11.0), ('a3_eps1', 2.0)]:
            r, Mk = calm_mass_profile(M, 5.0, 1.0, rsp, 1.2e-10, gamma, point=True, step=True)
            out[f'{M:.0e}_{gname}'] = float((M + Mk[-1]) / M)
    return out


if __name__ == '__main__':
    print('K3', k3_check())
