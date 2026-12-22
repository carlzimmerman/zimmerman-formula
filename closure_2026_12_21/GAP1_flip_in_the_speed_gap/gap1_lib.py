"""GAP1 (FROZEN_CRITERIA.md, 525055b1b5): shared constants and the law's projected shear. Adopts nothing. kappa = 1/2 FITTED."""
import numpy as np; TRAPZ = getattr(np, "trapezoid", None) or np.trapz
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; Gk = 4.30091e-6; KMS2 = 1e6 / 3.0856775814913673e19     # kpc (km/s)^2 / Msun ; (km/s)^2/kpc -> m/s^2
R_SUB = np.concatenate([np.geomspace(60, 100, 4), np.geomspace(100, 160, 4)[1:], np.geomspace(160, 250, 4)[1:], [400., 630., 1000.]]); NS = len(R_SUB) - 1; RINGS = [(0, 3), (3, 6), (6, 9)]; OUT_R = [(9, 10), (10, 11), (11, 12)]
MB = np.array([10.6, 10.9, 11.1, 11.3, 11.5, 11.7, 12.2])
def m_halo(M, r, a0):                                            # the law's own halo: X M, X = (sqrt(1 + 4 x^2) - 1) / 2, x^2 = a0 / g_N
    x2 = a0 / (Gk * M / r ** 2 * KMS2); return M * (np.sqrt(1 + 4 * x2) - 1) / 2
def dsig_law(M, R, a0, rcut=1000., halo_only=False, n=1500):     # Msun/pc^2 ; R, rcut in kpc ; point mass plus the halo cut at rcut
    out = np.empty(len(R))
    for i, Ri in enumerate(R):
        u = np.linspace(0, np.arccosh(max(rcut / Ri, 1.0)), n); r = Ri * np.cosh(u); h = 1e-4; rho = (m_halo(M, r * (1 + h), a0) - m_halo(M, r * (1 - h), a0)) / (2 * h * r) / (4 * np.pi * r * r)
        S = 2 * TRAPZ(rho * r, u)                                                       # l = R sinh u, dl = r du
        M2 = m_halo(M, Ri, a0) + TRAPZ(4 * np.pi * r * r * rho * (1 - np.tanh(u)) * Ri * np.sinh(u), u)          # sqrt(1 - R^2/r^2) = tanh u
        out[i] = (M2 + (0 if halo_only else M)) / (np.pi * Ri ** 2) - S
    return out / 1e6
LMG = np.arange(9.0, 15.01, 0.05)
def table(R, a0, rcut=1000.): return np.array([dsig_law(10 ** l, R, a0, rcut) for l in LMG])                             # [mass, R]
