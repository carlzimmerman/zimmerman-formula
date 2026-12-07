#!/usr/bin/env python3
"""PSR1 field tables (PSR1_CRITERIA.md, Models and Controls K0). Builds the Milky Way's gravitational field g_R, g_z on an
(R, z) grid for

  L   the exact AQUAL field, div[ mu(|grad Phi| / a0) grad Phi ] = 4 pi G rho_b, mu(x) = x / (1 + x)
      (the record's law g^2 / (a0 + g) = g_N), isolated, both footings (never pooled);
  H   the record's like-for-like LCDM PREDICTION halo (LFL1: four M200 values, Dutton & Maccio 2014 c(M), Cautun+20
      contraction; functions copied from closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py lines 40-75),
      Newtonian, added to the same baryons (one table per M200; information column flags LFL1's best mass);
  Hfit (information) the round NFW the record fitted to the rotation curve on the same census (CFG553's fit to Ou+24,
      stored in MWC1's tab file of the census, variant B1_s1), Newtonian, added to the same baryons;
  N   (information) Newton on the baryons alone;

on MWC1's census rows (halo-free lowest / middle / highest total stellar mass, and McMillan's census as information).

Solver: own axisymmetric finite-volume solver in (R, z >= 0) (cell-centred, 5-point, symmetry at R = 0 and z = 0),
nonuniform grid (uniform in R to 20 kpc, geometric beyond; geometric in z from a fine first cell), outer boundary at
about 3000 kpc with the spherical potential of the total mass (Newton: -GM/r; AQUAL: the algebraic law's monopole
potential, deep-regime sqrt(G M a0) ln r), sparse LU each Picard step on mu with relaxation 2/3.

  python3 -I psr1_field.py            build everything, write psr1_fields/*.npz and psr1_field.out
Single thread. kappa = 1/2 FITTED. Adopts nothing. A halo is a comparison model only.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import hashlib, json, math, sys, time
sys.dont_write_bytecode = True       # never write __pycache__ into MWC1 / MWS2 (read-only imports) or this lane
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.interpolate import RegularGridInterpolator
from scipy.special import j0, j1

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MWC1_RUN = os.path.join(ROOT, "closure_2026_12_07", "MWC1_milky_way_census_bracket", "run")
OUTD = os.path.join(HERE, "psr1_fields")
LOG = []
T0 = time.time()


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); LOG.append(s)


# ------------------------------------------------------------------ units: kpc, Msun, km/s (the record's)
G = 4.30091e-6                       # kpc (km/s)^2 / Msun (CFG514 line 48, LFL1 line 42)
KPC_M = 3.0856775814913673e19
ACC = 1e6 / KPC_M                    # (km/s)^2/kpc -> m/s^2
A0_SI = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0 = {k: v / ACC for k, v in A0_SI.items()}
R0 = 8.122                           # kpc, CFG514 line 55 / mwc1_common R0
H0 = 67.7
RHO_CRIT = 3 * (H0 / 1e3) ** 2 / (8 * math.pi * G)   # Msun/kpc^3 (CFG514 line 58; LFL1 line 42 'RHO')
MCM = 5.43e10                        # McMillan census stellar mass (mwc1_common MCM; s = M / MCM)

# ------------------------------------------------------------------ McMillan 2017 baryons, copied from CFG514 lines 61-88
PC2, PC3 = 1e6, 1e9
S0_THIN, RD_THIN, ZD_THIN = 896.0 * PC2, 2.50, 0.300
S0_THICK, RD_THICK, ZD_THICK = 183.0 * PC2, 3.02, 0.900
RHO0_B, ALPHA_B, R0_B, RCUT_B, Q_B = 98.4 * PC3, 1.8, 0.075, 2.1, 0.5
R_FID = 8.33
S0_HI = 10.0 * PC2 / math.exp(-4.0 / R_FID - R_FID / 7.0)
S0_H2 = 2.0 * PC2 / math.exp(-12.0 / R_FID - R_FID / 1.5)


def rho_stars_mcm(R, z):
    z = np.abs(z)
    thin = (S0_THIN / (2 * ZD_THIN)) * np.exp(-z / ZD_THIN - R / RD_THIN)
    thick = (S0_THICK / (2 * ZD_THICK)) * np.exp(-z / ZD_THICK - R / RD_THICK)
    rp = np.maximum(np.sqrt(R * R + (z / Q_B) ** 2), 1e-7)
    return thin + thick + RHO0_B / (1 + rp / R0_B) ** ALPHA_B * np.exp(-(rp / RCUT_B) ** 2)


def rho_gas(R, z):
    """McMillan 2017 HI + H2 = CFG514 rho_baryon - rho_stars_only (MWC1: 'gas = McMillan 2017 HI + H2, unchanged')."""
    z = np.abs(z)
    Rs = np.maximum(R, 1e-6)
    with np.errstate(over="ignore"):          # cosh overflows far from the plane -> density 0, as in CFG514
        hi = (S0_HI * np.exp(-4.0 / Rs - Rs / 7.0) / (4 * 0.085)) / np.cosh(z / (2 * 0.085)) ** 2
        h2 = (S0_H2 * np.exp(-12.0 / Rs - Rs / 1.5) / (4 * 0.045)) / np.cosh(z / (2 * 0.045)) ** 2
    return hi + h2


# ------------------------------------------------------------------ MWC1 census (read-only import)
sys.path.insert(0, MWC1_RUN)
import mwc1_common as MC             # noqa: E402  (imports MWS2's lian_profile read-only; install() is NOT called)
INP = json.load(open(os.path.join(MWC1_RUN, "mwc1_inputs.json")))


def cfg_grid_geometry():
    """CFG514's default Grid() geometry (n 200, first 0.02, growth 1.045), the grid on which MWC1's hook normalises."""
    d = 0.02 * 1.045 ** np.arange(200)
    Re = np.concatenate([[0.0], np.cumsum(d)]); Rc = 0.5 * (Re[:-1] + Re[1:])
    RR, ZZ = np.meshgrid(Rc, Rc, indexing="ij")
    VOL = Rc[:, None] * d[:, None] * d[None, :]
    return RR, ZZ, VOL


def cfg_grid_mass(fun):
    RR, ZZ, VOL = cfg_grid_geometry()
    return float(2 * np.sum(2 * math.pi * fun(RR, ZZ) * VOL))        # mwc1_common._grid_mass


def census_density(tag):
    """B1_s1 of MWC1's tab: s * hook(stars) + gas, s = M / 5.43e10, hook = composite rescaled to McMillan's grid mass."""
    c = INP["census"][tag]; spec = c["spec"]; s = c["M"] / MCM
    if spec["kind"] == "mcmillan":
        stars = rho_stars_mcm; norm = 1.0
    else:
        f = MC.density_for(spec, rho_stars_mcm)
        norm = cfg_grid_mass(rho_stars_mcm) / cfg_grid_mass(f)
        stars = lambda R, z, f=f, n=norm: n * f(R, z)
    return (lambda R, z: s * stars(R, z) + rho_gas(R, z)), dict(s=s, norm=norm)


def select_census():
    hf = [k for k in INP["rows"] if INP["census"][k].get("halo_free")]
    hf = sorted(hf, key=lambda k: INP["census"][k]["M"])
    n = len(hf)
    mids = [hf[n // 2]] if n % 2 else [hf[n // 2 - 1], hf[n // 2]]
    sel = [("low", hf[0])] + [(f"middle{'' if len(mids) == 1 else i + 1}", m) for i, m in enumerate(mids)] + [("high", hf[-1])]
    return hf, sel + [("mcmillan_info", "mcm")]


# ------------------------------------------------------------------ grid and solver
GL_X = np.array([-math.sqrt(0.6), 0.0, math.sqrt(0.6)]); GL_W = np.array([5 / 9, 8 / 9, 5 / 9])


class Grid:
    def __init__(self, f, Lu=20.0, Lout=3000.0):
        self.f = f
        hR, qR = 0.2 / f, 1 + 0.08 / f
        dR = [hR] * int(round(Lu / hR))
        while sum(dR) < Lout:
            dR.append(dR[-1] * qR)
        dz = [0.01 / f]
        while sum(dz) < Lout:
            dz.append(dz[-1] * (1 + 0.06 / f))
        self.dR, self.dz = np.array(dR), np.array(dz)
        self.Re = np.concatenate([[0.0], np.cumsum(self.dR)]); self.ze = np.concatenate([[0.0], np.cumsum(self.dz)])
        self.Rc = 0.5 * (self.Re[:-1] + self.Re[1:]); self.zc = 0.5 * (self.ze[:-1] + self.ze[1:])
        self.nR, self.nz = len(self.Rc), len(self.zc)
        self.dRf, self.dzf = np.diff(self.Rc), np.diff(self.zc)
        self.AR = self.Re[1:-1, None] * self.dz[None, :]
        self.AZ = (self.Rc * self.dR)[:, None] * np.ones((1, self.nz - 1))
        self.ARo = self.Re[-1] * self.dz; self.AZo = self.Rc * self.dR
        self.dR_o, self.dz_o = self.dR[-1] / 2, self.dz[-1] / 2
        self.rbR = np.sqrt(self.Re[-1] ** 2 + self.zc ** 2); self.rbZ = np.sqrt(self.Rc ** 2 + self.ze[-1] ** 2)
        idx = np.arange(self.nR * self.nz).reshape(self.nR, self.nz)
        self.rows = np.concatenate([idx.ravel(), idx[:-1, :].ravel(), idx[1:, :].ravel(), idx[:, :-1].ravel(), idx[:, 1:].ravel()])
        self.cols = np.concatenate([idx.ravel(), idx[1:, :].ravel(), idx[:-1, :].ravel(), idx[:, 1:].ravel(), idx[:, :-1].ravel()])

    def desc(self):
        iR = np.searchsorted(self.Re, R0) - 1
        return (f"level f = {self.f}: {self.nR} x {self.nz} cells; dR = {self.dR[0]:.3f} kpc to 20 kpc then x{1 + 0.08 / self.f:.3f}; "
                f"dz first {self.dz[0]:.4f} kpc x{1 + 0.06 / self.f:.3f} (dz at z 0.1 / 1 / 5 kpc: "
                + " / ".join(f"{self.dz[np.searchsorted(self.ze, z) - 1]:.4f}" for z in (0.1, 1.0, 5.0))
                + f"); box R, z to {self.Re[-1]:.0f} / {self.ze[-1]:.0f} kpc; dR at R0 {self.dR[iR]:.3f}")

    def cell_mass(self, rho):
        """int rho R dR dz per cell (2 pi omitted), 3 x 3 Gauss-Legendre."""
        M = np.zeros((self.nR, self.nz))
        for a in range(3):
            Rq = self.Rc + 0.5 * self.dR * GL_X[a]
            for b in range(3):
                zq = self.zc + 0.5 * self.dz * GL_X[b]
                RR, ZZ = np.meshgrid(Rq, zq, indexing="ij")
                M += GL_W[a] * GL_W[b] * rho(RR, ZZ) * RR
        return M * 0.25 * self.dR[:, None] * self.dz[None, :]

    def faces(self, Phi, pbR, pbZ):
        fR = np.zeros((self.nR + 1, self.nz)); fZ = np.zeros((self.nR, self.nz + 1))
        fR[1:-1, :] = (Phi[1:, :] - Phi[:-1, :]) / self.dRf[:, None]
        fR[-1, :] = (pbR - Phi[-1, :]) / self.dR_o
        fZ[:, 1:-1] = (Phi[:, 1:] - Phi[:, :-1]) / self.dzf[None, :]
        fZ[:, -1] = (pbZ - Phi[:, -1]) / self.dz_o
        return fR, fZ

    def grad(self, Phi, pbR, pbZ):
        fR, fZ = self.faces(Phi, pbR, pbZ)
        return 0.5 * (fR[:-1] + fR[1:]), 0.5 * (fZ[:, :-1] + fZ[:, 1:])     # Rc, zc are cell midpoints

    def face_gmag(self, Phi, pbR, pbZ):
        fR, fZ = self.faces(Phi, pbR, pbZ)
        gRc, gZc = 0.5 * (fR[:-1] + fR[1:]), 0.5 * (fZ[:, :-1] + fZ[:, 1:])
        mR = np.hypot(fR[1:-1], 0.5 * (gZc[:-1] + gZc[1:]))
        mZ = np.hypot(fZ[:, 1:-1], 0.5 * (gRc[:, :-1] + gRc[:, 1:]))
        mRo = np.hypot(fR[-1], gZc[-1]); mZo = np.hypot(fZ[:, -1], gRc[:, -1])
        return mR, mZ, mRo, mZo

    def matrix(self, kR, kZ, kRo, kZo):
        cR = self.AR / self.dRf[:, None] * kR; cZ = self.AZ / self.dzf[None, :] * kZ
        bR = self.ARo / self.dR_o * kRo; bZ = self.AZo / self.dz_o * kZo
        diag = np.zeros((self.nR, self.nz))
        diag[:-1, :] -= cR; diag[1:, :] -= cR; diag[:, :-1] -= cZ; diag[:, 1:] -= cZ
        diag[-1, :] -= bR; diag[:, -1] -= bZ
        vals = np.concatenate([diag.ravel(), cR.ravel(), cR.ravel(), cZ.ravel(), cZ.ravel()])
        n = self.nR * self.nz
        return sparse.csc_matrix((vals, (self.rows, self.cols)), shape=(n, n)), bR, bZ


def law_g(gN, a0):
    """the record's law, g^2 / (a0 + g) = g_N solved for g."""
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))


def mu_law(x):
    return x / (1 + x)


def phi_sph_aqual(M, a0, r):
    rr = np.geomspace(100.0, float(np.max(r)) * 1.01, 40001)
    g = law_g(G * M / rr ** 2, a0)
    Phi = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(rr))])
    return np.interp(np.log(r), np.log(rr), Phi)


def solve(gr, Mcell, a0=None, tol=1e-9, maxit=300, omega=2.0 / 3.0):
    """returns dict(Phi, dPdR, dPdz, it, change, Mtot). Newton if a0 is None, else exact AQUAL with mu_law."""
    Mtot = 4 * math.pi * float(np.sum(Mcell))
    rhs0 = 4 * math.pi * G * Mcell
    one_R, one_Z = np.ones_like(gr.AR), np.ones_like(gr.AZ)
    pbR_N, pbZ_N = -G * Mtot / gr.rbR, -G * Mtot / gr.rbZ

    def lin(kR, kZ, kRo, kZo, pbR, pbZ):
        A, bR, bZ = gr.matrix(kR, kZ, kRo, kZo)
        rhs = rhs0.copy(); rhs[-1, :] -= bR * pbR; rhs[:, -1] -= bZ * pbZ
        return splu(A).solve(rhs.ravel()).reshape(gr.nR, gr.nz)

    PhiN = lin(one_R, one_Z, np.ones(gr.nz), np.ones(gr.nR), pbR_N, pbZ_N)
    if a0 is None:
        dR, dz = gr.grad(PhiN, pbR_N, pbZ_N)
        return dict(Phi=PhiN, dPdR=dR, dPdz=dz, it=1, change=0.0, Mtot=Mtot)
    pbR, pbZ = phi_sph_aqual(Mtot, a0, gr.rbR), phi_sph_aqual(Mtot, a0, gr.rbZ)
    # first step: mu from the algebraic law applied to the Newtonian face gradients (QUMOND-like start)
    m = gr.face_gmag(PhiN, pbR_N, pbZ_N)
    k = [mu_law(law_g(x, a0) / a0) for x in m]
    Phi = lin(*k, pbR, pbZ)
    sel = (gr.Rc[:, None] < 30) & (gr.zc[None, :] < 10)
    gprev = np.hypot(*gr.grad(Phi, pbR, pbZ))
    change, it = 1.0, 1
    while it < maxit:
        m = gr.face_gmag(Phi, pbR, pbZ)
        k = [mu_law(x / a0) for x in m]
        Phi = (1 - omega) * Phi + omega * lin(*k, pbR, pbZ)
        gnow = np.hypot(*gr.grad(Phi, pbR, pbZ))
        change = float(np.max(np.abs(gnow - gprev)[sel] / gnow[sel])); gprev = gnow; it += 1
        if change < tol:
            break
    dR, dz = gr.grad(Phi, pbR, pbZ)
    return dict(Phi=Phi, dPdR=dR, dPdz=dz, it=it, change=change, Mtot=Mtot)


def out_arrays(gr, sol, Rlo=0.5, Rhi=17.5, zhi=5.6):
    """signed fields in m/s^2 on the cell centres of the output box, mirrored to z < 0."""
    iR = (gr.Rc >= Rlo) & (gr.Rc <= Rhi); iz = gr.zc <= zhi
    R = gr.Rc[iR]; zp = gr.zc[iz]
    gR = -sol["dPdR"][np.ix_(iR, iz)] * ACC; gz = -sol["dPdz"][np.ix_(iR, iz)] * ACC
    z = np.concatenate([-zp[::-1], zp])
    return R, z, np.concatenate([gR[:, ::-1], gR], axis=1), np.concatenate([-gz[:, ::-1], gz], axis=1)


# ------------------------------------------------------------------ LFL1's predicted halo, copied unchanged from
# closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py lines 40-75 (functions nfw_M, c200, cautun_dm, baryon_profile)
LFL1_INPUTS = json.load(open(os.path.join(ROOT, "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json")))
MASSES = list(LFL1_INPUTS["M200_list"])
RHO = RHO_CRIT


def nfw_M(M200, c, r):
    r200 = (3 * M200 / (4 * math.pi * 200 * RHO)) ** (1 / 3); rs = r200 / c; m = math.log(1 + c) - c / (1 + c)
    x = np.asarray(r) / rs
    return M200 * (np.log1p(x) - x / (1 + x)) / m


def c200(M200):
    cm = LFL1_INPUTS["c_M"]; return 10 ** (cm["a"] + cm["b"] * math.log10(M200 * cm["h_pivot"] / cm["pivot_Msun_over_h"]))


def cautun_dm(M200, c, Mb, r_out):
    p = LFL1_INPUTS["contraction"]["cautun20"]; Mt0 = nfw_M(M200, c, r_out); Mdm0 = (1 - p["f_b_cosmic"]) * Mt0; m = Mdm0.copy()
    for _ in range(200):
        m = 0.5 * m + 0.5 * p["A"] * (Mt0 / (m + Mb(r_out))) ** p["B"] * Mdm0
    return m


def baryon_profile(d, var):
    R2 = np.array(d["grids"]["P2_R"])
    N = d["predictions"]["footing_independent"]["NFW"][var]; f = N["NFW_fit"]
    Vb2 = np.array(N["P2"]["Vc"]) ** 2 - G * nfw_M(f["M200"], f["c"], R2) / R2
    Mb = np.maximum.accumulate(np.maximum(R2 * Vb2 / G, 0.0))
    return lambda r: np.interp(np.asarray(r), R2, Mb, left=0.0, right=Mb[-1]) * np.where(np.asarray(r) < R2[0], (np.asarray(r) / R2[0]) ** 3, 1.0)


def halo_V(d, M200, var, r):
    r = np.asarray(r, dtype=float); Mb = baryon_profile(d, var)
    return np.sqrt(G * (Mb(r) + cautun_dm(M200, c200(M200), Mb, r)) / r)


def add_sph(R, z, gR, gz, Menc_fun):
    """add a round mass M(<r) (Newtonian) to the signed fields (m/s^2)."""
    RR, ZZ = np.meshgrid(R, z, indexing="ij")
    r = np.sqrt(RR ** 2 + ZZ ** 2)
    g = G * Menc_fun(r.ravel()).reshape(r.shape) / r ** 2 * ACC
    return gR - g * RR / r, gz - g * ZZ / r


# ------------------------------------------------------------------ reading the tables
def interp(R, z, A):
    return RegularGridInterpolator((R, z), A, bounds_error=True)


def at(F, Rq, zq):
    p = np.array([[Rq, zq]])
    return float(interp(F["R"], F["z"], F["gR"])(p)[0]), float(interp(F["R"], F["z"], F["gz"])(p)[0])


def vc(F, Rq):
    return math.sqrt(max(-at(F, Rq, 0.0)[0] * Rq / ACC, 0.0))


ZK = (0.2, 0.5, 1.0, 1.5)
KZ_UNIT = 2 * math.pi * G * 1e6 * ACC   # K_z / (2 pi G) in Msun/pc^2: divide m/s^2 by this


# ------------------------------------------------------------------ K0 (a): Newtonian K_z of an exponential disc
def kz_expdisc_ref(S0, Rd, h, R, z, kmax=300.0, n=600001):
    """semi-analytic (Hankel) K_z and g_R of rho = S0 exp(-R/Rd) exp(-|z|/h) / (2h); (km/s)^2/kpc, K_z > 0 toward plane."""
    k = np.linspace(1e-7, kmax, n); a = 1.0 / h
    S = S0 * Rd ** 2 / (1 + (k * Rd) ** 2) ** 1.5
    km = np.where(np.abs(k - a) < 1e-9, 1e-9, k - a)
    W = (np.exp(-k * z) - np.exp(-a * z)) / (2 * h * (k + a)) + (np.exp(-a * z) - np.exp(-k * z)) / (2 * h * km)
    Wp = np.exp(-k * z) / (2 * h * (k + a)) + (np.exp(-a * z) - np.exp(-k * z)) / (2 * h * km) + np.exp(-a * z) / (2 * h * (k + a))
    Kz = 2 * math.pi * G * np.trapz(k * S * j0(k * R) * W, k)
    dPdR = 2 * math.pi * G * np.trapz(k * S * j1(k * R) * Wp, k)
    return Kz, dPdR


def main():
    os.makedirs(OUTD, exist_ok=True)
    P("=" * 110)
    P("PSR1 field tables: L (exact AQUAL, mu = x/(1+x)), H (LFL1 predicted halo), Hfit, N on MWC1 census rows")
    P("kappa = 1/2 FITTED; footings never pooled; adopts nothing; a halo is a comparison model only")
    P(f"a0 canonical {A0_SI['canonical']!r} / alt {A0_SI['alt']!r} m/s^2; R0 {R0} kpc; z_Sun 0 (the census files place the Sun in the symmetry plane)")
    P("=" * 110)
    LEV = (1.0, 1.5, 2.0)
    GRIDS = {f: Grid(f) for f in LEV}
    for f in LEV:
        P("  grid " + GRIDS[f].desc())
    PROD = 2.0
    checks = []

    def check(ok, msg):
        checks.append((bool(ok), msg)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")

    # ---------------- census
    hf, SEL = select_census()
    P("\n--- census rows (MWC1 run/mwc1_inputs.json, rows list, halo_free = true; Q_ point twins and C_MUTATE are not in that list)")
    for k in hf:
        P(f"    {k:<16} M* {INP['census'][k]['M']:.4e}  spec {json.dumps(INP['census'][k]['spec'])}")
    P("  taken: " + "; ".join(f"{lab} = {t} ({INP['census'][t]['M']:.4e})" for lab, t in SEL)
      + "  [16 rows: the median falls between two rows equidistant from it, so both are taken]")

    # ---------------- K0 (a) exponential disc, Newtonian
    P("\n--- K0 (a): Newtonian K_z of an exponential disc (Sigma0 896 Msun/pc^2, R_d 2.5, h 0.3 exponential) at R0 vs Hankel reference")
    S0d, Rd, hd = 896.0 * PC2, 2.5, 0.3
    rho_d = lambda R, z: S0d / (2 * hd) * np.exp(-R / Rd - np.abs(z) / hd)
    refs = {z: kz_expdisc_ref(S0d, Rd, hd, R0, z) for z in (0.1,) + ZK + (0.0,)}
    for f in (1.5, 2.0):
        gr = GRIDS[f]; sol = solve(gr, gr.cell_mass(rho_d))
        R, z, gR, gz = out_arrays(gr, sol); F = dict(R=R, z=z, gR=gR, gz=gz)
        dev = []
        for zz in (0.1,) + ZK:
            kz = -at(F, R0, zz)[1] / ACC; dev.append(kz / refs[zz][0] - 1)
        gr0 = -at(F, R0, 0.0)[0] / ACC
        P(f"    f = {f}: K_z/ref - 1 at z 0.1/0.2/0.5/1.0/1.5 = " + " / ".join(f"{d:+.4%}" for d in dev)
          + f"; g_R(R0,0)/ref - 1 = {gr0 / refs[0.0][1] - 1:+.4%} (information)")
        if f == PROD:
            check(max(abs(d) for d in dev) < 0.02, f"K0(a) exponential-disc K_z within 2 % (production grid): max |dev| {max(abs(d) for d in dev):.4%}")

    # ---------------- K0 (b) spherical test mass in AQUAL
    P("\n--- K0 (b): AQUAL solver on a Plummer sphere (M 5e10, b 1.5 kpc) vs the algebraic law's V_c (exact in spherical symmetry)")
    Mp, bp = 5e10, 1.5
    rho_p = lambda R, z: 3 * Mp / (4 * math.pi * bp ** 3) * (1 + (R * R + z * z) / bp ** 2) ** -2.5
    for foot in ("canonical", "alt"):
        for f in (1.5, 2.0):
            gr = GRIDS[f]; sol = solve(gr, gr.cell_mass(rho_p), a0=A0[foot])
            R, z, gR, gz = out_arrays(gr, sol); F = dict(R=R, z=z, gR=gR, gz=gz)
            devs = []
            for Rq in (1.0, 2.0, 4.0, 8.122, 12.0, 16.0):
                gN = G * Mp * Rq / (Rq ** 2 + bp ** 2) ** 1.5
                ve = math.sqrt(Rq * law_g(gN, A0[foot])); devs.append(vc(F, Rq) / ve - 1)
            # off-plane direction check at r = 6 kpc, 45 degrees (inside the output box)
            rq = 6.0 / math.sqrt(2); gRq, gzq = at(F, rq, rq)
            gN = G * Mp * 6.0 / (6.0 ** 2 + bp ** 2) ** 1.5
            dmag = math.hypot(gRq, gzq) / ACC / law_g(gN, A0[foot]) - 1
            P(f"    [{foot}] f = {f}: Picard it {sol['it']} (change {sol['change']:.1e}); V_c/law - 1 at R 1/2/4/8.12/12/16 = "
              + " / ".join(f"{d:+.4%}" for d in devs) + f"; |g| at 45 deg r = 6: {dmag:+.4%}")
            if f == PROD:
                check(max(abs(d) for d in devs + [dmag]) < 0.01, f"K0(b) [{foot}] AQUAL spherical V_c within 1 %: max |dev| {max(abs(d) for d in devs + [dmag]):.4%}")

    # ---------------- LFL1 halo copy: reproduce the seal note's deposited rows (as LFL1's own K1)
    P("\n--- LFL1 halo copy check (LFL1's K1 recipe): V at 8.178 and 20 kpc on Ou+24's radii, CFG553 sealed tab, cautun20 rows")
    d553 = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))
    ou = json.load(open(os.path.join(ROOT, "closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json")))["rows"]
    Rou = np.array([r["R"] for r in ou])
    dep = [r for r in json.load(open(os.path.join(ROOT, "closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_predicted.json")))["rows"] if r["contraction"] == "cautun20"]
    worst = 0.0
    for row in dep:
        Vt = halo_V(d553, row["M200"], row["baryons"], Rou)
        for g_, w in ((float(np.interp(8.178, Rou, Vt)), row["V_R0"]), (float(np.interp(20.0, Rou, Vt)), row["V_20"])):
            worst = max(worst, abs(g_ / w - 1))
    check(worst < 1e-9, f"LFL1 halo copy reproduces SBP1_lcdm_predicted.json ({len(dep)} cautun20 rows x 2 numbers): max rel diff {worst:.1e}")

    # ---------------- the census solves
    TABLES = {}       # (model, footing, census) -> {f: F}
    INFO = {}
    for lab, tag in SEL:
        rho, meta = census_density(tag)
        tabf = os.path.join(MWC1_RUN, f"tab_{tag}.json")
        dtab = json.load(open(tabf)); sha = hashlib.sha256(open(tabf, "rb").read()).hexdigest()
        rowsj = json.load(open(os.path.join(MWC1_RUN, "out", tag, "rows.json")))
        best = {ft: rowsj["G12"][ft]["best_mass"] for ft in ("canonical", "alt")}
        mg = cfg_grid_mass(rho); mg_tab = dtab["baryon_variants"]["B1_s1"]["Mb_grid"]
        P(f"\n--- census {lab} = {tag}: M* {INP['census'][tag]['M']:.4e}; s {meta['s']:.5f}; hook norm {meta['norm']:.6f}; "
          f"CFG-grid baryon mass {mg:.6e} vs MWC1 tab B1_s1 Mb_grid {mg_tab:.6e} ({mg / mg_tab - 1:+.2e}); tab sha256 {sha[:16]}")
        check(abs(mg / mg_tab - 1) < 1e-6, f"[{tag}] baryon density reconstructs MWC1's B1_s1 grid mass")
        fit = dtab["predictions"]["footing_independent"]["NFW"]["B1_s1"]["NFW_fit"]
        Mb_lfl = baryon_profile(dtab, "B1_s1")
        INFO[tag] = dict(label=lab, M=INP["census"][tag]["M"], best_mass=best, nfw_fit=fit, tab_sha256=sha)
        for f in LEV:
            gr = GRIDS[f]; t1 = time.time()
            Mc = gr.cell_mass(rho)
            solN = solve(gr, Mc)
            R, z, gRN, gzN = out_arrays(gr, solN)
            TABLES.setdefault(("N", "-", tag), {})[f] = dict(R=R, z=z, gR=gRN, gz=gzN)
            for i, M in enumerate(MASSES):
                gRh, gzh = add_sph(R, z, gRN, gzN, lambda r, M=M: cautun_dm(M, c200(M), Mb_lfl, r))
                TABLES.setdefault((f"H_M{M / 1e10:03.0f}", "-", tag), {})[f] = dict(R=R, z=z, gR=gRh, gz=gzh)
            gRf, gzf = add_sph(R, z, gRN, gzN, lambda r: nfw_M(fit["M200"], fit["c"], r))
            TABLES.setdefault(("Hfit", "-", tag), {})[f] = dict(R=R, z=z, gR=gRf, gz=gzf)
            for foot in ("canonical", "alt"):
                sol = solve(gr, Mc, a0=A0[foot])
                R, z, gRL, gzL = out_arrays(gr, sol)
                TABLES.setdefault(("L", foot, tag), {})[f] = dict(R=R, z=z, gR=gRL, gz=gzL, it=sol["it"], change=sol["change"])
                P(f"    f = {f} [{foot}] AQUAL Picard it {sol['it']}, last change {sol['change']:.1e}; M_tot {sol['Mtot']:.4e}")
            P(f"    f = {f} done in {time.time() - t1:.1f} s (total {time.time() - T0:.0f} s)")

        # (d) V_c(R0) against MWC1's stored values (B1_s1)
        Fp = lambda m, ft="-": TABLES[(m, ft, tag)][PROD]
        Vtab_nfw = dtab["predictions"]["footing_independent"]["NFW"]["B1_s1"]["P2"]["Vc_R0"]
        Vb_tab = math.sqrt(Vtab_nfw ** 2 - G * nfw_M(fit["M200"], fit["c"], R0) / R0)
        vN, vF = vc(Fp("N"), R0), vc(Fp("Hfit"), R0)
        check(abs(vN / Vb_tab - 1) < 0.01, f"K0(d) [{tag}] N V_c(R0) {vN:.2f} vs MWC1 tab baryons (NFW Vc - fitted NFW) {Vb_tab:.2f} km/s ({vN / Vb_tab - 1:+.3%})")
        check(abs(vF / Vtab_nfw - 1) < 0.01, f"K0(d) [{tag}] Hfit V_c(R0) {vF:.2f} vs MWC1 tab NFW Vc_R0 {Vtab_nfw:.2f} km/s ({vF / Vtab_nfw - 1:+.3%})")
        for M in MASSES:
            vH = vc(Fp(f"H_M{M / 1e10:03.0f}"), R0); vref = float(halo_V(dtab, M, "B1_s1", np.array([R0]))[0])
            check(abs(vH / vref - 1) < 0.01, f"K0(d) [{tag}] H M200 {M:.3g} V_c(R0) {vH:.2f} vs LFL1 halo_V on MWC1's tab {vref:.2f} km/s ({vH / vref - 1:+.3%})")
        for foot in ("canonical", "alt"):
            vL = vc(Fp("L", foot), R0)
            pd = dtab["predictions"][foot]["PD"]["B1_s1"]["P2"]["Vc_R0"]; rm = dtab["predictions"][foot]["RMv"]["B1_s1"]["P2"]["Vc_R0"]
            P(f"  [info] K0(d) [{tag}] [{foot}] L V_c(R0) {vL:.2f} km/s; MWC1 stores no AQUAL-with-the-law model: its PD (QUMOND, "
              f"exponential nu, a0 {dtab['settings']['a0_SI'][foot]}) {pd:.2f}, RMv {rm:.2f} ({vL / pd - 1:+.3%} vs PD); not graded")

    # ---------------- (c) ladder and the printed table
    P("\n--- K0 (c): grid ladder at R0 (f = 1.5 vs 2.0; f = 1.0 beside as information); K_z = -g_z, g_R signed")
    for key in sorted(TABLES):
        m, ft, tag = key; T = TABLES[key]; worst = 0.0; parts = []
        for zz in (0.2, 0.5, 1.0):
            a2, a15, a1 = (at(T[f], R0, zz) for f in (2.0, 1.5, 1.0))
            dk, dr = a15[1] / a2[1] - 1, a15[0] / a2[0] - 1
            worst = max(worst, abs(dk), abs(dr))
            parts.append(f"z {zz}: K_z {dk:+.3%} g_R {dr:+.3%} (f1 {a1[1] / a2[1] - 1:+.2%}/{a1[0] / a2[0] - 1:+.2%})")
        check(worst < 0.02, f"K0(c) {m:<7}{ft:<10}{tag:<14} max |change| {worst:.3%}; " + "; ".join(parts))

    P("\n--- K_z(R0, z) for z = 0.2 / 0.5 / 1.0 / 1.5 kpc [1e-10 m/s^2] (K_z/2piG in Msun/pc^2) and g_R(R0, 0) [1e-10 m/s^2], production grid")
    for lab, tag in SEL:
        P(f"  census {lab} {tag} (M* {INP['census'][tag]['M']:.4e}; LFL1 best M200 canonical {INFO[tag]['best_mass']['canonical']:.3g}, alt {INFO[tag]['best_mass']['alt']:.3g}; "
          f"Hfit M200 {INFO[tag]['nfw_fit']['M200']:.4g} c {INFO[tag]['nfw_fit']['c']:.3f})")
        for key in [k for k in sorted(TABLES) if k[2] == tag]:
            F = TABLES[key][PROD]
            kz = [-at(F, R0, zz)[1] for zz in ZK]
            P(f"    {key[0]:<7}{key[1]:<10} K_z " + " / ".join(f"{v / 1e-10:7.4f} ({v / KZ_UNIT:6.1f})" for v in kz)
              + f"   g_R {at(F, R0, 0.0)[0] / 1e-10:+8.4f}")
        for foot in ("canonical", "alt"):
            FL = TABLES[("L", foot, tag)][PROD]
            for M in MASSES:
                FH = TABLES[(f"H_M{M / 1e10:03.0f}", "-", tag)][PROD]
                r = [(-at(FL, R0, zz)[1]) / (-at(FH, R0, zz)[1]) - 1 for zz in ZK]
                P(f"    L[{foot}] / H_M{M / 1e10:03.0f} - 1: K_z " + " / ".join(f"{v:+.2%}" for v in r)
                  + f"; g_R(R0,0) {at(FL, R0, 0.0)[0] / at(FH, R0, 0.0)[0] - 1:+.2%}")

    # ---------------- write the tables (production grid)
    P("\n--- tables written (production grid f = 2.0): psr1_fields/<model>[_<footing>]__<census>.npz")
    man = {}
    for key, T in sorted(TABLES.items()):
        m, ft, tag = key; F = T[PROD]
        name = f"{m}{'' if ft == '-' else '_' + ft}__{tag}.npz"
        meta = dict(model=m, footing=None if ft == "-" else ft, census=tag, census_label=INFO[tag]["label"], Mstar=INFO[tag]["M"],
                    a0_SI=A0_SI.get(ft), R0_kpc=R0, z_sun_kpc=0.0, grid_level=PROD, units="R, z kpc; g_R, g_z m/s^2 signed (negative = toward centre / toward plane for z > 0)",
                    lfl1_best_M200=INFO[tag]["best_mass"], hfit_nfw=INFO[tag]["nfw_fit"], mwc1_tab_sha256=INFO[tag]["tab_sha256"],
                    picard=dict(it=F.get("it"), change=F.get("change")))
        path = os.path.join(OUTD, name)
        np.savez(path, R=F["R"], z=F["z"], g_R=F["gR"], g_z=F["gz"], meta=json.dumps(meta))
        man[name] = hashlib.sha256(open(path, "rb").read()).hexdigest()
        P(f"    {name:<44} {F['gR'].shape[0]} x {F['gR'].shape[1]}  sha256 {man[name]}")
    json.dump(dict(files=man, census=INFO, masses=MASSES), open(os.path.join(OUTD, "manifest.json"), "w"), indent=1, default=float)

    # ---------------- K0 (e): Delta a = 0 for a pulsar at the Sun (through psr1_eval's own code)
    P("\n--- K0 (e): psr1_eval on a pulsar placed at the Sun (d = 0) and a mirror pair")
    sys.path.insert(0, HERE)
    import psr1_eval as EV
    FL = EV.load_fields(ROOT)
    worst = 0.0
    for key, F in FL.items():
        for (l, b) in ((0.0, 0.0), (90.0, 30.0), (200.0, -60.0)):
            r = EV.delta_a(F, l, b, 0.0)
            worst = max(worst, abs(r["dalos"]), abs(r["vert"]), abs(r["plane"]))
    check(worst == 0.0, f"K0(e) Delta a_los at the Sun = 0 exactly for every table and direction (max |value| {worst:.1e} m/s^2)")
    F = FL[sorted(FL)[0]]
    up, dn = EV.delta_a(F, 30.0, 40.0, 1.0), EV.delta_a(F, 30.0, -40.0, 1.0)
    P(f"    information: mirror pair b = +-40 deg, d 1 kpc ({sorted(FL)[0]}): {up['dalos']:.4e} / {dn['dalos']:.4e} m/s^2 (equal by symmetry with z_Sun = 0)")
    mut = EV.delta_a(F, 30.0, 40.0, 1.0, mutate=True)
    P(f"    information: MUTATE (n reversed) on the same pulsar: {mut['dalos']:.4e} m/s^2 (= minus the primary)")

    nok = sum(c[0] for c in checks)
    P(f"\nK0 checks: {nok} / {len(checks)} pass" + ("" if nok == len(checks) else "; FAILED: " + " | ".join(c[1][:90] for c in checks if not c[0])))
    P(f"run time {time.time() - T0:.0f} s")
    open(os.path.join(HERE, "psr1_field.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
