"""MWH1 (criteria section 3.1): adds shape E to MWC1's composite density hook (mwc1_common, imported read-only, extended in
memory only). E = single exponential, R_d = 2.64 kpc (Licquia & Newman 2016), unit Sigma at R0, Lian Table 1 vertical:
the same construction as MWC1's F and L shapes. Also: the Valenti-region disc mass D (criteria section 2.5)."""
import math, os, sys
import numpy as np
MWC1 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "MWC1_milky_way_census_bracket", "run"))
sys.path.insert(0, MWC1)
import mwc1_common as M   # noqa: E402

RD_E = 2.64
_make_comp0, _disc_mass0 = M.make_comp, M.disc_mass


def sigma_E(R, Rd=RD_E):
    return np.exp(-(np.asarray(R, float) - M.R0) / Rd)


def make_comp(disc, Sigma0, Mb, Rd=RD_E):
    if disc != "E":
        return _make_comp0(disc, Sigma0, Mb)
    S0 = Sigma0 * M.PC2
    return lambda R, z: S0 * sigma_E(R, Rd) * M._vert_lian(z) + Mb * M.bulge_unit(R, z)


def disc_mass(disc, Sigma0, Rmax=60.0, n=600001, Rd=RD_E):
    if disc != "E":
        return _disc_mass0(disc, Sigma0, Rmax, n)
    R = np.linspace(0.0, Rmax, n)
    return float(2 * math.pi * np.trapz(sigma_E(R, Rd) * R, R) * Sigma0 * M.PC2)


M.make_comp = make_comp          # density_for() looks the name up at call time
M.disc_mass = disc_mass

L_MAX, B_MAX = math.radians(10.0), math.radians(9.5)


def valenti_region_disc(disc, Sigma0, Rd=RD_E, nd=1601, nl=201, nb=191):
    """model disc mass (Msun) in |l| < 10, |b| < 9.5 deg, d in [R0/2, 2 R0] from the Sun at R0 (criteria 2.5)."""
    f = make_comp(disc, Sigma0, 0.0, Rd)
    d = np.linspace(M.R0 / 2, 2 * M.R0, nd); l = np.linspace(-L_MAX, L_MAX, nl); b = np.linspace(-B_MAX, B_MAX, nb)
    D, Lg, B = np.meshgrid(d, l, b, indexing="ij")
    x = M.R0 - D * np.cos(B) * np.cos(Lg); y = D * np.cos(B) * np.sin(Lg); z = D * np.sin(B)
    rho = f(np.hypot(x, y), z) * D ** 2 * np.cos(B)
    return float(np.trapz(np.trapz(np.trapz(rho, b, axis=2), l, axis=1), d))
