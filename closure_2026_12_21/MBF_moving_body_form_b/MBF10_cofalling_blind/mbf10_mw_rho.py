"""MBF10 (copied from MBF6 unchanged except the import): the host's held charge density rho_G from a Milky Way baryon model (the law's phantom density).

Model (stated, not fitted here): Miyamoto-Nagai stellar disc M = 5.0e10 Msun, a = 3.0 kpc, b = 0.28 kpc;
Miyamoto-Nagai gas disc M = 1.0e10 Msun, a = 7.0 kpc, b = 0.10 kpc; Hernquist bulge M = 0.9e10 Msun, a = 0.5 kpc.
rho_G = -(1/4 pi G) div[(nu(|g_N|/a0) - 1) g_N] (g_N as a vector, pointing inwards), nu(y) = 1/2 + sqrt(1/4 + 1/y) (simple law, QUMOND form of the
phantom density), by central differences. Evaluated at (R, z) = (8.2, 0) kpc (the wide binary, in the disc plane),
(8.2, 1.0) kpc (off the plane, for scale) and at Galactocentric r = 104 kpc towards b = 70 deg (Pal 4).
"""
import json
import numpy as np
from mbf10_core import GM_SUN, KPC, PC, G_SI, FOOT

MSUN_KG = GM_SUN / G_SI
COMP = [('mn', 5.0e10, 3.0, 0.28), ('mn', 1.0e10, 7.0, 0.10), ('hq', 0.9e10, 0.5, None)]


def gN(R, z):
    """Newtonian acceleration (gR, gz) in m/s^2 at (R, z) in kpc."""
    gR = 0.0; gz = 0.0
    for kind, M, a, b in COMP:
        GM = M * GM_SUN
        Rm, zm, am = R * KPC, z * KPC, a * KPC
        if kind == 'mn':
            bm = b * KPC
            B = np.sqrt(zm ** 2 + bm ** 2)
            D = (Rm ** 2 + (am + B) ** 2) ** 1.5
            gR += -GM * Rm / D
            gz += -GM * zm * (am + B) / (B * D)
        else:
            r = np.sqrt(Rm ** 2 + zm ** 2)
            g = GM / (r + am) ** 2
            gR += -g * Rm / r
            gz += -g * zm / r
    return gR, gz


def rho_b(R, z):
    rho = 0.0
    for kind, M, a, b in COMP:
        Rm, zm, am = R * KPC, z * KPC, a * KPC
        Mk = M * MSUN_KG
        if kind == 'mn':
            bm = b * KPC
            B = np.sqrt(zm ** 2 + bm ** 2)
            num = am * Rm ** 2 + (am + 3 * B) * (am + B) ** 2
            den = (Rm ** 2 + (am + B) ** 2) ** 2.5 * B ** 3
            rho += bm ** 2 * Mk / (4 * np.pi) * num / den
        else:
            r = np.sqrt(Rm ** 2 + zm ** 2)
            rho += Mk / (2 * np.pi) * am / (r * (r + am) ** 3)
    return rho


def phantom(R, z, a0, h=1e-3):
    """-(1/4 pi G) div[(nu-1) g_N] in kg/m^3, axisymmetric divergence in (R, z)."""
    def F(Rq, zq):
        gR, gz = gN(Rq, zq)
        y = np.hypot(gR, gz) / a0
        nu = 0.5 + np.sqrt(0.25 + 1.0 / y)
        return (nu - 1) * gR, (nu - 1) * gz
    hR = h * max(R, 1.0); hz = h * max(abs(z), 1.0)
    FRp, _ = F(R + hR, z); FRm, _ = F(R - hR, z)
    _, Fzp = F(R, z + hz); _, Fzm = F(R, z - hz)
    FR0, _ = F(R, z)
    div = (FRp - FRm) / (2 * hR * KPC) + FR0 / (R * KPC) + (Fzp - Fzm) / (2 * hz * KPC)
    return -div / (4 * np.pi * G_SI)   # g = -grad Phi, so div g = -4 pi G rho


def rho_G(footing, where):
    a0 = FOOT[footing]
    if where == 'WB':
        R, z = 8.2, 0.0
    else:
        b = np.radians(70.0)
        R, z = 104.0 * np.cos(b), 104.0 * np.sin(b)
    return phantom(R, z, a0)


if __name__ == '__main__':
    MSUN_PC3 = MSUN_KG / PC ** 3
    out = {}
    lines = []
    for ft in ('canonical', 'alt'):
        a0 = FOOT[ft]
        for lab, (R, z) in (('R8.2_z0', (8.2, 0.0)), ('R8.2_z1', (8.2, 1.0)),
                            ('r104_b70', (104 * np.cos(np.radians(70)), 104 * np.sin(np.radians(70))))):
            gR, gz = gN(R, z)
            gn = np.hypot(gR, gz)
            g = 0.5 * gn + np.sqrt(0.25 * gn ** 2 + gn * a0)
            ph = phantom(R, z, a0)
            rb = rho_b(R, z)
            out[f'{ft}_{lab}'] = dict(R_kpc=R, z_kpc=z, gN=gn, g_law=g, v_c_kms=np.sqrt(g * R * KPC) / 1e3 if z == 0 else None,
                                      rho_ph_kg_m3=ph, rho_ph_Msun_pc3=ph / MSUN_PC3, rho_b_Msun_pc3=rb / MSUN_PC3)
            lines.append(f"{ft:9s} {lab:9s} gN={gn:.4e} g_law={g:.4e} rho_ph={ph / MSUN_PC3:.4e} Msun/pc^3 "
                         f"({ph:.3e} kg/m^3) rho_b={rb / MSUN_PC3:.4e}")
    txt = "\n".join(lines)
    print(txt)
    json.dump(out, open('mbf10_mw_rho.json', 'w'), indent=1)
    open('mbf10_mw_rho.out', 'w').write(txt + "\n")
