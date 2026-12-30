"""D07/D08 shared machinery: the axisymmetric AQUAL field of the FTC2 static reduction,
the baryon models, the coincidence-set diagnostics and the run harness.

Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt never pooled.
Cold dark energy is a gravitating field component, never a particle.

THE EQUATION SOLVED (THE_WHOLE_THEORY.md section 3, line 74 of FTC2, exact form):
    div[ mu(|grad Phi|/a0) grad Phi ] = 4 pi G rho_ordinary,   mu(x) = x/(1+x) - eps
with g = -grad Phi.  Then
    g_c = (1-mu) g,      D = g_c/a0,      mu(x) = x/(1+x)  =>  D = mu     (exact identity)
    rho_c = -div( (1-mu) grad Phi ) / (4 pi G)                            (exact)
    coincidence set  Omega = { D >= D0 } = { |g| >= a0 D0/(1-D0) }        (gradient constraint)

Discretisation: finite volume on a cylindrical (R, z>0) grid, symmetry at z = 0 (zero flux),
Dirichlet at R = Rmax and z = Zmax from the exact spherical law of the enclosed baryon mass.
Picard: freeze mu, solve the linear variable-coefficient problem exactly, under-relax.
Units: kpc, km/s, Msun; G = 4.30091e-6 (km/s)^2 kpc / Msun.
"""
import json
import math
import os
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, "runs")
os.makedirs(OUTDIR, exist_ok=True)

G = 4.30091e-6                     # (km/s)^2 kpc / Msun
A0 = {"canonical": 2.887912e3,     # (km/s)^2 / kpc  (9.360324825e-11 m/s^2)
      "alt": 3.490388e3}           # (km/s)^2 / kpc  (1.131203541e-10 m/s^2)
D0 = 0.0741
EPS = 0.0
KPC_KM_S_YR = 9.777922e8           # 1 kpc/(km/s) in years
MSUN_PC3_IN_KG_M3 = 6.7699e-20     # 1 Msun/pc^3 in kg/m^3
K_SI = 500.0 * 0.1                 # 500 cm^2/g = 50 m^2/kg  (1 cm^2/g = 0.1 m^2/kg)
Q_TOUCH = 0.15
V_B = 200e3                        # m/s
COLD_SHARE = 5.41


# ----------------------------------------------------------------------------- law
def mu_of(x):
    """mu(x) = x/(1+x) - eps, with eps faded out below the threshold (as crd1_field.py)."""
    x = np.asarray(x, float)
    if EPS == 0.0:
        return x / (1.0 + x)
    return x / (1.0 + x) - EPS * np.minimum(1.0, (x / 0.08) ** 2)


def law_g(gN, a0):
    """Total pull of the law: g_N = g^2/(a0+g)."""
    gN = np.asarray(gN, float)
    return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * a0 * gN))


def gc_of(gN, a0):
    return law_g(gN, a0) - gN


def x_threshold(D0=D0):
    """|g|/a0 at the coincidence boundary: D = mu = D0 => x = D0/(1-D0)."""
    return D0 / (1.0 - D0)


# ----------------------------------------------------------------------------- baryons
DEFAULT = dict(Sigma_star=33.06e6,   # Msun/kpc^2 at R0
               Rd=2.64,              # kpc
               h_star=0.30,          # kpc, sech^2
               Sigma_gas=13.2e6,     # Msun/kpc^2 at R0
               Rd_gas=3.5,
               h_gas=0.13,           # kpc, Gaussian
               M_bulge=1.0e10,       # Msun, Hernquist
               a_bulge=0.5,          # kpc
               R0=8.122)


def rho_baryons(R, z, p):
    """Msun/kpc^3.  R, z broadcastable arrays."""
    R = np.asarray(R, float)
    z = np.asarray(z, float)
    R0 = p["R0"]
    out = np.zeros(np.broadcast(R, z).shape)
    # stars: exponential in R, sech^2 in z
    Sig = p["Sigma_star"] * np.exp(-(R - R0) / p["Rd"])
    out += Sig * (1.0 / np.cosh(z / p["h_star"]) ** 2) / (2.0 * p["h_star"])
    # gas: exponential in R, Gaussian in z
    Sg = p["Sigma_gas"] * np.exp(-(R - R0) / p["Rd_gas"])
    out += Sg * np.exp(-0.5 * (z / p["h_gas"]) ** 2) / (math.sqrt(2 * math.pi) * p["h_gas"])
    # bulge: Hernquist
    r = np.sqrt(R * R + z * z) + 1e-6
    out += p["M_bulge"] * p["a_bulge"] / (2 * math.pi * r * (r + p["a_bulge"]) ** 3)
    return out


def _trap(y, x):
    if hasattr(np, "trapezoid"):
        return np.trapezoid(y, x)
    return np.trapz(y, x)


def column_baryons(R, p, zmax=8.0, nz=4000):
    z = np.linspace(0.0, zmax, nz)
    rho = rho_baryons(R, z, p)
    return 2.0 * _trap(rho, z)


def rho_cells(gr, p):
    """Cell-averaged baryon density on the half-space grid (Msun/kpc^3).

    The vertical profiles are integrated over each cell, so a layer thinner than one cell still
    carries its exact column (this matters for the gas and for the thin-disc controls).
    """
    from scipy.special import erf
    R = gr.Rc[:, None]
    z1 = (gr.zf[:-1])[None, :]
    z2 = (gr.zf[1:])[None, :]
    dz = gr.dz
    R0 = p["R0"]
    out = np.zeros((gr.NR, gr.NZ))
    Sig = p["Sigma_star"] * np.exp(-(R - R0) / p["Rd"])
    if p.get("vert", "sech2") == "sech2":
        h = p["h_star"]
        out += Sig * (np.tanh(z2 / h) - np.tanh(z1 / h)) / (2 * dz)
    else:
        h = p["h_star"]
        out += Sig * (erf(z2 / (math.sqrt(2) * h)) - erf(z1 / (math.sqrt(2) * h))) / (2 * dz)
    Sg = p["Sigma_gas"] * np.exp(-(R - R0) / p["Rd_gas"])
    hg = p["h_gas"]
    out += Sg * (erf(z2 / (math.sqrt(2) * hg)) - erf(z1 / (math.sqrt(2) * hg))) / (2 * dz)
    # bulge: smooth, point value at the cell centre is adequate
    zc = gr.zc[None, :]
    r = np.sqrt(R ** 2 + zc ** 2) + 1e-6
    out += p["M_bulge"] * p["a_bulge"] / (2 * np.pi * r * (r + p["a_bulge"]) ** 3)
    return out


def freeman_gauss_gR(Rq, Sigma0, Rd, h, nk=600, kmin=1e-4, kmax=30.0):
    """Exact Newtonian radial pull of an exponential disc with a Gaussian vertical profile.

    Independent quadrature (Bessel + vertical Green's function); used as a solver control.
    """
    from scipy.special import j1
    k = np.linspace(kmin, kmax, nk)
    Sk = Sigma0 * Rd * Rd / (1 + k * k * Rd * Rd) ** 1.5
    zz = np.linspace(-8 * h, 8 * h, 4001)
    Gz = np.exp(-0.5 * (zz / h) ** 2) / (math.sqrt(2 * math.pi) * h)
    out = []
    for r in np.atleast_1d(Rq):
        Iz = np.array([np.trapz(Gz * np.exp(-kk * np.abs(zz)), zz) for kk in k])
        out.append(-2 * math.pi * G * np.trapz(k * j1(k * r) * Sk * Iz, k))
    return np.array(out)


def freeman_gauss_Kz(Rq, zq, Sigma0, Rd, h, nk=800, kmin=1e-5, kmax=40.0):
    """Exact Newtonian vertical force |g_z|/(2 pi G) of an exponential disc with a Gaussian
    vertical profile, at (Rq, zq), in Msun/pc^2.  Independent quadrature, solver control."""
    from scipy.special import j0
    k = np.linspace(kmin, kmax, nk)
    Sk = Sigma0 * Rd * Rd / (1 + k * k * Rd * Rd) ** 1.5
    zz = np.linspace(-8 * h, 8 * h, 4001)
    Gz = np.exp(-0.5 * (zz / h) ** 2) / (math.sqrt(2 * math.pi) * h)
    out = []
    for r, z in zip(np.atleast_1d(Rq), np.atleast_1d(zq)):
        Iz = np.array([np.trapz(Gz * np.sign(z - zz) * np.exp(-kk * np.abs(z - zz)), zz) for kk in k])
        # g_z = -dPhi/dz = -2 pi G int dk J0(kR) int dz' rho~(k,z') sign(z-z') e^{-k|z-z'|}
        out.append(abs(-2 * math.pi * G * np.trapz(k * j0(k * r) * Sk * Iz, k)) / 1e6)
    return np.array(out)


# ----------------------------------------------------------------------------- solver
class Grid:
    def __init__(self, Rmax=32.0, Zmax=16.0, dR=0.15, dz=0.06):
        self.dR, self.dz = dR, dz
        self.NR = int(round(Rmax / dR))
        self.NZ = int(round(Zmax / dz))
        self.Rmax = self.NR * dR
        self.Zmax = self.NZ * dz
        self.Rc = (np.arange(self.NR) + 0.5) * dR
        self.zc = (np.arange(self.NZ) + 0.5) * dz
        self.Rf = np.arange(self.NR + 1) * dR
        self.zf = np.arange(self.NZ + 1) * dz
        # areas and volumes
        self.A_R = 2 * math.pi * self.Rf[1:] * dz          # (NR,)  R-faces between i,i+1  (+ outer face)
        self.A_z = 2 * math.pi * self.Rc[:, None] * dR      # (NR,1) z-face area per cell
        self.V = 2 * math.pi * self.Rc[:, None] * dR * dz

    pass


def spherical_enclosed(R, z, rho):
    """M_b(<r) from the grid density, per spherical radius r (bin by radius)."""
    RR, ZZ = np.meshgrid(R, z, indexing="ij")
    rad = np.sqrt(RR ** 2 + ZZ ** 2).ravel()
    dm = (rho * (2 * math.pi * R[:, None] * (R[1] - R[0]) * (z[1] - z[0]))).ravel() * 2.0
    order = np.argsort(rad)
    rad, dm = rad[order], dm[order]
    cum = np.cumsum(dm)
    return rad, cum


def analytic_newton(gr, p, Nk=500, kmax=25.0, nzb=801):
    """Exact Newtonian potential and its gradients of the baryon model on the grid.

    Discs: exponential in R, Gaussian or sech^2 in z, via the exact Bessel/vertical-Green
    representation  Phi = -2 pi G int dk J0(kR) Sigma~(k) Iz(k,z),  Iz = int dz' Gz(z') e^{-k|z-z'|}.
    Bulge: Hernquist, closed form.  Used as the *reference* in the nonlinear solve.
    """
    from scipy.special import j0, j1
    R = gr.Rc
    z = gr.zc
    Npad = 1
    while Npad < 2 * gr.NZ + 2:
        Npad *= 2
    k = (np.arange(Nk) + 1) * kmax / Nk
    dk = kmax / Nk
    J0m = j0(np.outer(k, R))                      # (Nk,NR)
    J1m = j1(np.outer(k, R))
    Phi = np.zeros((gr.NR, gr.NZ))
    dR = np.zeros((gr.NR, gr.NZ))
    dz = np.zeros((gr.NR, gr.NZ))

    def disc(Sig0, Rd, h, prof, chunk=40):
        Sk = Sig0 * Rd * Rd / (1 + k * k * Rd * Rd) ** 1.5
        if prof == "gauss":
            zb = np.linspace(-10 * h, 10 * h, nzb)
            Gz = np.exp(-0.5 * (zb / h) ** 2) / (math.sqrt(2 * math.pi) * h)
        else:
            zb = np.linspace(-14 * h, 14 * h, nzb)
            Gz = (1.0 / np.cosh(zb / h) ** 2) / (2 * h)
        w = Gz * (zb[1] - zb[0])
        Iz = np.zeros((Nk, gr.NZ))
        dzIz = np.zeros((Nk, gr.NZ))
        D = np.abs(z[None, :, None] - zb[None, None, :])                  # (1,NZ,nzb)
        S = np.sign(z[None, :, None] - zb[None, None, :])
        for a0 in range(0, Nk, chunk):
            a1 = min(Nk, a0 + chunk)
            E = np.exp(-k[a0:a1, None, None] * D)                          # (c,NZ,nzb)
            Iz[a0:a1] = np.einsum("kjb,b->kj", E, w)
            dzIz[a0:a1] = np.einsum("kjb,b->kj", -k[a0:a1, None, None] * S * E, w)
        return Sk, Iz, dzIz

    for name, prof in (("star", p.get("vert", "sech2")), ("gas", "gauss")):
        key = "Sigma_" + ("star" if name == "star" else "gas")
        if p.get(key, 0.0) <= 0:
            continue
        Sig0 = p[key] * math.exp(p["R0"] / (p["Rd"] if name == "star" else p["Rd_gas"]))
        Rd = p["Rd"] if name == "star" else p["Rd_gas"]
        h = p["h_star"] if name == "star" else p["h_gas"]
        Sk, Iz, dzIz = disc(Sig0, Rd, h, prof)
        Phi += -2 * math.pi * G * (J0m.T @ (Iz * Sk[:, None] * dk))
        dz += -2 * math.pi * G * (J0m.T @ (dzIz * Sk[:, None] * dk))
        dR += 2 * math.pi * G * (J1m.T @ (Iz * (k * Sk)[:, None] * dk))
    # Hernquist bulge
    if p["M_bulge"] > 0:
        a = p["a_bulge"]
        r = np.sqrt(R[:, None] ** 2 + z[None, :] ** 2) + 1e-9
        Phi += -G * p["M_bulge"] / (r + a)
        dz += -G * p["M_bulge"] * z[None, :] / (r * (r + a) ** 2)
        dR += -G * p["M_bulge"] * R[:, None] / (r * (r + a) ** 2)
    return Phi, dR, dz


class Ref:
    """Reference potential with the RIGHT vertical structure and the right radial monopole.

    Phi_ref(R,z) = Phi_sph(R, 0) + Phi_slab(R,z),  where
      * Phi_sph is the exact spherical-law potential of the same enclosed baryon mass, evaluated
        at the midplane radius R (this carries the radial monopole correctly);
      * Phi_slab is the local slab solution, d/dz[mu g_z] = 4 pi G rho_b, i.e.
        g_z^slab(R,z) = -4 pi G Sigma_b(R,z)/mu_slab  with Sigma_b(R,z) = int_0^z rho_b dz.
    Then dPhi_ref/dz = -g_z^slab is already the correct vertical force (to slab accuracy), so the
    correction delta is small in BOTH directions and a zero boundary condition on it is harmless.
    A purely spherical reference was tried first and gave a vertical force that grew with z
    (14 per cent high at z = 2 kpc): the flat geometry needs its own vertical reference.
    """

    def __init__(self, gr, rho, a0):
        rad, cum = spherical_enclosed(gr.Rc, gr.zc, rho)
        self.rad, self.M = rad, cum
        self.Mtot = float(cum[-1])
        rmax = math.hypot(gr.Rmax, gr.Zmax) * 1.2
        self.rr = np.geomspace(max(1e-3, rad[0] * 0.3), rmax, 4000)
        M = np.interp(self.rr, rad, cum)
        gN = G * M / self.rr ** 2
        self.g = law_g(gN, a0)
        seg = 0.5 * (self.g[1:] + self.g[:-1]) * np.diff(self.rr)
        I = np.concatenate([[0.0], np.cumsum(seg)])
        self.Phi = -(I[-1] - I)
        # ---- slab piece
        Sig = np.concatenate([np.zeros((gr.NR, 1)),
                              np.cumsum(0.5 * (rho[:, 1:] + rho[:, :-1]) * gr.dz, axis=1)],
                             axis=1)                        # (NR, NZ) int_0^z rho dz
        gR_sph = np.interp(gr.Rc, self.rr, self.g)                    # (NR,) spherical |g| at r = R
        gz = -4 * math.pi * G * Sig / 0.5                             # first guess, mu = 0.5
        for _ in range(30):
            gmag = np.sqrt(np.maximum(gR_sph[:, None], 0) ** 2 + gz ** 2)
            mu = mu_of(gmag / a0)
            gz = -4 * math.pi * G * Sig / np.maximum(mu, 1e-6)
        self.gz_slab = gz                                             # (NR, NZ), <= 0
        # Phi_slab(R,z) = -int_0^z g_z dz'   (so that dPhi/dz = -g_z)
        integ = -np.concatenate([np.zeros((gr.NR, 1)),
                                 np.cumsum(0.5 * (gz[:, 1:] + gz[:, :-1]) * gr.dz, axis=1)], axis=1)
        self.Phi_slab = integ
        self.Phi_mid = np.interp(gr.Rc, self.rr, self.Phi)            # Phi_sph at (R,0)

    def phi_grid(self, gr):
        return self.Phi_slab + self.Phi_mid[:, None]

    def phi_bc(self, gr):
        """same formula on the boundary faces."""
        Nb = np.zeros((gr.NR, gr.NZ))
        Nb[-1, :] = self.Phi_slab[-1, :] + float(np.interp(gr.Rmax, self.rr, self.Phi))
        Nb[:, -1] = self.Phi_slab[:, -1] + self.Phi_mid
        return Nb

    def phi(self, R, z):
        r = np.sqrt(np.asarray(R, float) ** 2 + np.asarray(z, float) ** 2)
        return np.interp(r, self.rr, self.Phi)

    def gmag(self, R, z):
        r = np.sqrt(np.asarray(R, float) ** 2 + np.asarray(z, float) ** 2)
        return np.interp(r, self.rr, self.g)


def flux_div(gr, mu_c, phi_c, phi_bc=None):
    """Cell-integrated  oint mu grad(phi).n dA  with the solver's own stencil (half space)."""
    NR, NZ = gr.NR, gr.NZ
    AR_d = gr.A_R[:, None] / gr.dR
    Az_d = gr.A_z / gr.dz
    mu_R = 0.5 * (mu_c[:-1, :] + mu_c[1:, :])
    mu_z = 0.5 * (mu_c[:, :-1] + mu_c[:, 1:])
    cR = mu_R * AR_d[:-1]
    cz = mu_z * Az_d
    f = np.zeros((NR, NZ))
    f[:-1, :] += cR * (phi_c[1:, :] - phi_c[:-1, :])
    f[1:, :] += cR * (phi_c[:-1, :] - phi_c[1:, :])
    f[:, :-1] += cz * (phi_c[:, 1:] - phi_c[:, :-1])
    f[:, 1:] += cz * (phi_c[:, :-1] - phi_c[:, 1:])
    if phi_bc is not None:
        f[-1, :] += mu_c[-1, :] * AR_d[-1] * (phi_bc[-1, :] - phi_c[-1, :])
        f[:, -1] += mu_c[:, -1] * Az_d[:, 0] * (phi_bc[:, -1] - phi_c[:, -1])
    return f


def solve_aqual(gr, rho, a0, p=None, tol=1e-4, maxit=80, omega=0.7, verbose=False):
    """Picard solve of div[mu grad Phi] = 4 pi G rho on the half-space grid.

    Phi = Phi_ref + delta, with Phi_ref the exact spherical-law potential of the same enclosed
    mass.  delta solves div[mu grad delta] = 4 pi G rho - div[mu grad Phi_ref] with delta = 0
    on the outer boundary, so no monopole is ever imposed on a box.
    """
    NR, NZ = gr.NR, gr.NZ
    n = NR * NZ
    idx = np.arange(n).reshape(NR, NZ)
    rhs0 = 4 * math.pi * G * rho * gr.V
    ref = Ref(gr, rho, a0)
    if p is not None:
        # reference = the EXACT Newtonian potential of the same baryon model; the correction then
        # carries only the MOND part (smooth, monopole-like), and the Dirichlet data on it are
        # Phi_sph(r_bc) - Phi_ref(r_bc).
        Phi_ref, dR_N, dz_N = analytic_newton(gr, p)
    else:
        Phi_ref = ref.phi_grid(gr)
        dR_N = np.zeros_like(Phi_ref)
        dz_N = np.zeros_like(Phi_ref)
    Phi_ref_bc = np.zeros((NR, NZ))
    Phi_ref_bc[-1, :] = Phi_ref[-1, :] + dR_N[-1, :] * (0.5 * gr.dR)
    Phi_ref_bc[:, -1] = Phi_ref[:, -1] + dz_N[:, -1] * (0.5 * gr.dz)
    delta_bc = np.zeros((NR, NZ))
    delta_bc[-1, :] = ref.phi(gr.Rmax, gr.zc) - Phi_ref_bc[-1, :]
    delta_bc[:, -1] = ref.phi(gr.Rc, gr.Zmax) - Phi_ref_bc[:, -1]

    AR_d = gr.A_R[:, None] / gr.dR
    Az_d = gr.A_z / gr.dz
    i_lo = idx[:-1, :].ravel(); i_hi = idx[1:, :].ravel()
    j_lo = idx[:, :-1].ravel(); j_hi = idx[:, 1:].ravel()
    idiag = idx.ravel()

    def assemble(mu_c):
        mu_R = 0.5 * (mu_c[:-1, :] + mu_c[1:, :])
        mu_z = 0.5 * (mu_c[:, :-1] + mu_c[:, 1:])
        cR = mu_R * AR_d[:-1]
        cz = mu_z * Az_d
        diag = np.zeros((NR, NZ))
        diag[:-1, :] += cR
        diag[1:, :] += cR
        diag[:, :-1] += cz
        diag[:, 1:] += cz
        diag[-1, :] += mu_c[-1, :] * AR_d[-1]
        diag[:, -1] += mu_c[:, -1] * Az_d[:, 0]
        rows = [idiag, i_lo, i_hi, j_lo, j_hi]
        cols = [idiag, i_hi, i_lo, j_hi, j_lo]
        # signs chosen so that (A phi)_i = + oint mu grad(phi).n dA over cell i  (outward positive),
        # matching flux_div() exactly; then A phi = 4 pi G rho V is div(mu grad phi) = 4 pi G rho
        vals = [-diag.ravel(), cR.ravel(), cR.ravel(), cz.ravel(), cz.ravel()]
        A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(n, n)).tocsr()
        return A

    delta = np.zeros((NR, NZ))
    phi = Phi_ref.copy()
    hist = []
    mu_c = None
    for it in range(maxit):
        gR = np.zeros((NR, NZ)); gz = np.zeros((NR, NZ))
        gR[:-1, :] = -(phi[1:, :] - phi[:-1, :]) / gr.dR
        gR[-1, :] = gR[-2, :]
        gz[:, :-1] = -(phi[:, 1:] - phi[:, :-1]) / gr.dz
        gz[:, -1] = gz[:, -2]
        gmag = np.sqrt(gR ** 2 + gz ** 2)
        mu_c = mu_of(gmag / a0)
        A = assemble(mu_c)
        # RHS = 4 pi G rho V - div[mu grad Phi_ref] ; delta = 0 on the outer boundary
        rhs = rhs0 - flux_div(gr, mu_c, Phi_ref, Phi_ref_bc)
        # Dirichlet data on delta: no monopole is imposed on a box, the reference carries it
        rhs[-1, :] += mu_c[-1, :] * AR_d[-1] * delta_bc[-1, :]
        rhs[:, -1] += mu_c[:, -1] * Az_d[:, 0] * delta_bc[:, -1]
        rhs = rhs.ravel()
        dnew = spla.spsolve(A.tocsc(), rhs).reshape(NR, NZ)
        d = np.max(np.abs(dnew - delta)) / max(np.max(np.abs(Phi_ref)), 1e-30)
        delta = (1 - omega) * delta + omega * dnew
        phi = Phi_ref + delta
        hist.append(d)
        if verbose and (it < 3 or it % 10 == 0):
            print("    it %2d  rel change %.2e" % (it, d), flush=True)
        if d < tol:
            break
    return dict(phi=phi, delta=delta, ref=ref, it=it, change=d, hist=hist, mu_c=mu_c)


def fields(gr, sol, a0):
    """Cell-centred g and mu, face-centred g_z, cold density and cold surface density."""
    phi = sol["phi"]
    NR, NZ = gr.NR, gr.NZ
    gR = np.zeros((NR, NZ))
    gR[:-1, :] = -(phi[1:, :] - phi[:-1, :]) / gr.dR
    gR[-1, :] = gR[-2, :]
    gz = np.zeros((NR, NZ))
    gz[:, :-1] = -(phi[:, 1:] - phi[:, :-1]) / gr.dz
    gz[:, -1] = gz[:, -2]
    gmag = np.sqrt(gR ** 2 + gz ** 2)
    mu = mu_of(gmag / a0)
    gcR = (1 - mu) * gR
    gcz = (1 - mu) * gz

    # divergence of g_c by finite volume -> rho_c  (Msun/kpc^3)
    flux = np.zeros((NR, NZ))
    # R faces: g_c,R on face = (gcR_i + gcR_{i+1})/2
    fR = 0.5 * (gcR[:-1, :] + gcR[1:, :])
    flux[:-1, :] += fR * gr.A_R[:-1][:, None]
    flux[1:, :] -= fR * gr.A_R[:-1][:, None]
    # z faces
    fz = 0.5 * (gcz[:, :-1] + gcz[:, 1:])
    flux[:, :-1] += fz * gr.A_z
    flux[:, 1:] -= fz * gr.A_z
    # z = 0 face: g_c,z(0+) is not zero at the sheet; the half-cell (i,0) carries the sheet.
    # Use the one-sided gradient at the plane: g_z(0+) obtained from the first cell's value.
    # In the finite-volume scheme the zero-flux plane face makes cell (i,0) hold the sheet's mass
    # automatically, so nothing is added here (see RESULT.md, section on the sheet).
    rhoz = -flux / gr.V / (4 * math.pi * G)
    # column: 2 * integral over z of rho_c (the sheet is inside cell 0)
    Sigmaz = 2.0 * np.sum(rhoz * gr.dz, axis=1)
    return dict(phi=phi, gR=gR, gz=gz, gmag=gmag, mu=mu, rho_c=rhoz, Sigma_c=Sigmaz,
                D=mu, x=gmag / a0)


# ----------------------------------------------------------------------------- MW diagnostics
def Kz_of_z(gr, f, zs, R0=8.122):
    """|g_z(R0,z)|/(2 pi G) in Msun/pc^2, interpolated from the z-faces."""
    gzf = -(f["phi"][:, 1:] - f["phi"][:, :-1]) / gr.dz     # (NR, NZ-1) at z = (j+1)dz
    i = int(np.argmin(np.abs(gr.Rc - R0)))
    zf = gr.zf[1:-1]
    K = np.abs(gzf[i, :]) / (2 * math.pi * G) / 1e6
    return np.interp(np.abs(zs), zf, K), zf, K


def profile_at_R(gr, f, R0=8.122):
    i = int(np.argmin(np.abs(gr.Rc - R0)))
    return dict(z=gr.zc, rho_c=f["rho_c"][i], rho_b=None, gz=f["gz"][i],
                gmag=f["gmag"][i], mu=f["mu"][i])


def h_stats(gr, f, R0=8.122, hmax=6.0):
    """h* (equivalent Gaussian), h50 (half column), h_Omega (D = D0), and the columns."""
    i = int(np.argmin(np.abs(gr.Rc - R0)))
    z = gr.zc
    rc = np.maximum(f["rho_c"][i], 0.0)
    sel = z < hmax
    Sig = 2.0 * np.trapz(rc[sel], z[sel])
    rho0 = float(np.interp(0.0, z, rc))
    hG = Sig / (math.sqrt(2 * math.pi) * rho0) if rho0 > 0 else float("nan")
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (rc[1:sel.sum()] + rc[:sel.sum() - 1]) * gr.dz)])
    half = 0.5 * (Sig / 2.0)
    j = int(np.argmax(cum >= half))
    h50 = z[min(j, sel.sum() - 1)]
    D = f["D"][i]
    jD = np.where(D < D0)[0]
    hOm = z[jD[0]] if len(jD) else float("nan")
    return dict(Sigma_c=Sig, rho_c0=rho0, h_G=hG, h50=h50, h_Omega=hOm,
                D0_plane=float(D[0]), mu_plane=float(f["mu"][i][0]))


def shell_mass_flux(gr, f, a0):
    """M_c(Omega) by the boundary-flux integral, and by the volume integral, for the control K7d."""
    # volume integral over the whole grid of rho_c (2 pi R dR dz * 2 for two sides)
    Mc_vol = float(np.sum(f["rho_c"] * gr.V) * 2.0)
    # boundary flux: on the grid boundary, (1-mu) g . n  (only the outer boundaries matter)
    NR, NZ = gr.NR, gr.NZ
    flux = 0.0
    # outer R face
    flux += float(np.sum((1 - f["mu"][-1, :]) * (-f["gR"][-1, :]) * gr.A_R[-1]))
    # outer z face
    flux += float(np.sum((1 - f["mu"][:, -1]) * (-f["gz"][:, -1]) * gr.A_z[:, 0]))
    return Mc_vol, flux / (4 * math.pi * G) * 2.0


def write_run(name, payload):
    path = os.path.join(OUTDIR, name + ".json")
    with open(path, "w") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True,
                  default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    return path


def banner(txt, sub=""):
    print("=" * 78)
    print(txt)
    if sub:
        print(sub)
    print("Information only; kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted.")
    print("=" * 78)
