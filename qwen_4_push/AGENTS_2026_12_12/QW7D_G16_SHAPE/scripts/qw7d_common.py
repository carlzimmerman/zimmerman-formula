#!/usr/bin/env python3
"""QW7D_G16_SHAPE common machinery (read-only record imports; writes nothing to the record).

Grid, baryon census and the two field solvers are PSR1's (closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/)
read-only: `mcm` = McMillan 2017, the same census and grid the record's G16 exact field used. The K_z table is
real_research/data/mw_kz11_bovyrix2013_table3.tsv; the DESI DR2 III anchors are DW1's dw1_results.json.

Conventions: kpc, Msun, (km/s). G = 4.30091e-6 kpc (km/s)^2/Msun; ACC = (km/s)^2/kpc -> m/s^2.
A cell's `Mcell` is M_phys/(4 pi) (PSR1's 2-pi-omitted convention): M(region) = 4 pi sum(Mcell over the region).
Footings never pooled: canonical a0 = 9.360324825027975e-11, alt = 1.1312035414413022e-10 m/s^2.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
PSR1 = os.path.join(REPO, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations")
sys.path.insert(0, PSR1)
import psr1_field as PF  # noqa: E402

G = PF.G
ACC = PF.ACC
A0 = dict(PF.A0)
A0SI = dict(PF.A0_SI)
R0 = PF.R0
KPC_M = PF.KPC_M
DESI = json.load(open(os.path.join(REPO, "closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json")))
KZ_FILE = os.path.join(REPO, "real_research/data/mw_kz11_bovyrix2013_table3.tsv")
G_PC = 4.30091e-3
LFL1 = {  # closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md section 4, km/s
    "canonical": {8.122: (217.6, 234.7), 20: (193.9, 204.8), 30: (184.7, 193.8),
                  40: (179.4, 188.0), 50: (176.1, 184.5), 60: (173.9, 182.1)},
    "alt": {8.122: (222.9, 240.0), 20: (200.9, 212.0), 30: (192.1, 201.5),
            40: (187.0, 195.9), 50: (183.8, 192.4), 60: (181.6, 190.1)},
}
ANCHOR_A = {"canonical": (1.325, 0.035), "alt": (1.145, 0.033)}
CHI2DOF_RECORD = {"canonical": 0.25838934031808614, "alt": 0.2168154358408744}
M80 = (6.36e11, 0.50e11)


def banner(txt):
    return "=" * 108 + "\n" + txt + "\n" + "=" * 108


# ------------------------------------------------------------------ the two law forms, frozen
def law_g(gN, a0, form):
    """|g| from |g_N|: LC = the card's g^2/(a0+g)=g_N; LQ = the brief's g^2-g_N^2 = a0 g_N."""
    gN = np.maximum(gN, 1e-300)
    if form == "LC":
        return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))
    return np.sqrt(gN * gN + a0 * gN)


def law_nu(gN, a0, form):
    return law_g(gN, a0, form) / np.maximum(gN, 1e-300)


def law_mu_lc(x):
    return x / (1.0 + x)


def law_mu_lq(x):
    return (np.sqrt(1.0 + 4.0 * x * x) - 1.0) / (2.0 * x)


def phi_sph_law(M, a0, r, form):
    """Monopole potential of the law: Phi(r) = int_1^kpc^r |g| dr' with |g| = law_g(GM/r'^2)."""
    rr = np.geomspace(1.0, float(np.max(r)) * 1.02, 60001)
    g = law_g(G * M / rr ** 2, a0, form)
    Phi = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(rr))])
    Phi = Phi - np.interp(math.log(1.0), np.log(rr), Phi)
    return np.interp(np.log(r), np.log(rr), Phi)


class Working:
    """The production grid, census, Newton field and the frozen face areas/volumes."""

    def __init__(self, f=2.0):
        self.gr = PF.Grid(f)
        self.rho, self.meta = PF.census_density("mcm")
        self.Mc = self.gr.cell_mass(self.rho)
        self.V = self.gr.Rc[:, None] * self.gr.dR[:, None] * self.gr.dz[None, :]
        self.Mb = 4 * math.pi * float(np.sum(self.Mc))
        self.solN = PF.solve(self.gr, self.Mc)
        self.pbR = -G * self.Mb / self.gr.rbR
        self.pbZ = -G * self.Mb / self.gr.rbZ
        self.Amat, self.bR, self.bZ = self.gr.matrix(
            np.ones_like(self.gr.AR), np.ones_like(self.gr.AZ), np.ones(self.gr.nz), np.ones(self.gr.nR))
        self.ARf = self.gr.Re[:, None] * self.gr.dz[None, :]          # faces 0..nR
        self.AZf = (self.gr.Rc * self.gr.dR)[:, None] * np.ones((1, self.gr.nz + 1))
        self.ss = np.sqrt(self.gr.Rc[:, None] ** 2 + self.gr.zc[None, :] ** 2)
        self.sorted_s = np.sort(self.ss.ravel())
        # cell mass (2pi-omitted: M_phys/(4 pi) per cell) -- NOT multiplied by V again
        self.sorted_m = self.Mc.ravel()[np.argsort(self.ss.ravel())]
        self.cum_m = np.cumsum(self.sorted_m)

    def Mb_of_s(self, r):
        return 4 * math.pi * float(np.interp(r, self.sorted_s, self.cum_m))

    def div_flux(self, FR, FZ):
        """Cell divergence of a face flux, with the face areas of the cell's own two faces."""
        return (self.ARf[1:, :] * FR[1:, :] - self.ARf[:-1, :] * FR[:-1, :]
                + self.AZf[:, 1:] * FZ[:, 1:] - self.AZf[:, :-1] * FZ[:, :-1]) / self.V


def phantom_aqual(w, footing):
    """S1: the record's exact AQUAL field's phantom, rho = lap(Phi_A - Phi_N)/(4 pi G) (QW6's C1 construction)."""
    gr = w.gr
    solA = PF.solve(gr, w.Mc, a0=A0[footing])
    Mph = (w.Amat @ (solA["Phi"] - w.solN["Phi"]).ravel()).reshape(gr.nR, gr.nz) / (4 * math.pi * G)
    mask = np.zeros_like(Mph, bool)
    mask[3:-10, 3:-10] = True
    rc = np.where(mask, Mph / w.V, 0.0)
    sc = PF.solve(gr, rc * w.V)
    field = Field(w, w.solN["dPdR"] + sc["dPdR"], w.solN["dPdz"] + sc["dPdz"])
    return rc, field, solA


def phantom_pointwise(w, footing, form):
    """S2: rho_c = -(1/4piG) div[(nu-1) grad Phi_N]; nu from the law form (the algebraic law at a point)."""
    gr, solN = w.gr, w.solN
    fR, fZ = gr.faces(solN["Phi"], w.pbR, w.pbZ)
    mR, mZ, mRo, mZo = gr.face_gmag(solN["Phi"], w.pbR, w.pbZ)
    FR = np.zeros((gr.nR + 1, gr.nz))
    FZ = np.zeros((gr.nR, gr.nz + 1))
    FR[1:-1, :] = -(law_nu(mR, A0[footing], form) - 1.0) * fR[1:-1, :]
    FR[0, :] = 0.0
    FR[-1, :] = -(law_nu(mRo, A0[footing], form) - 1.0) * fR[-1, :]
    FZ[:, 1:-1] = -(law_nu(mZ, A0[footing], form) - 1.0) * fZ[:, 1:-1]
    FZ[:, 0] = 0.0
    FZ[:, -1] = -(law_nu(mZo, A0[footing], form) - 1.0) * fZ[:, -1]
    return -w.div_flux(FR, FZ) / (4 * math.pi * G)


def field_from_rho(w, rho_c, footing, form, bc_mass=None):
    """Total field by Poisson with the law's monopole BC; bc_mass defaults to the baryon mass (as PSR1's solver)."""
    gr = w.gr
    Mcell = w.Mc + rho_c * w.V
    Mbc = w.Mb if bc_mass is None else bc_mass
    pbR = phi_sph_law(Mbc, A0[footing], gr.rbR, form)
    pbZ = phi_sph_law(Mbc, A0[footing], gr.rbZ, form)
    rhs = 4 * math.pi * G * Mcell
    rhs[-1, :] -= w.bR * pbR
    rhs[:, -1] -= w.bZ * pbZ
    Phi = splu(w.Amat.tocsc()).solve(rhs.ravel()).reshape(gr.nR, gr.nz)
    dR, dZ = gr.grad(Phi, pbR, pbZ)
    return Field(w, dR, dZ)


def field_algebraic(w, footing, form):
    """The algebraic reading: g_tot = nu(|g_N|) g_N, the law exactly at every cell (not a gradient)."""
    nu = law_nu(np.hypot(w.solN["dPdR"], w.solN["dPdz"]), A0[footing], form)
    return Field(w, nu * w.solN["dPdR"], nu * w.solN["dPdz"])


class Field:
    """Signed field on the meridional half-plane; g at z=0 uses the first cell row (QW6's convention)."""

    def __init__(self, w, dR, dZ):
        gr = w.gr
        self.R = gr.Rc.copy()
        self.z = np.concatenate([[0.0], gr.zc])
        gRm = -dR * ACC
        gzm = -dZ * ACC
        self.gR = np.concatenate([gRm[:, :1], gRm], axis=1)
        self.gz = np.concatenate([np.zeros_like(gzm[:, :1]), gzm], axis=1)
        self.iR = RegularGridInterpolator((self.R, self.z), self.gR)
        self.iz = RegularGridInterpolator((self.R, self.z), self.gz)

    def at(self, R, z):
        p = np.array([[min(max(R, self.R[0]), self.R[-1]), min(max(z, 0.0), self.z[-1])]])
        return float(self.iR(p)[0]), float(self.iz(p)[0])

    def kz(self, R, z):
        return -self.at(R, z)[1]


def vc(field, R):
    return math.sqrt(max(-field.at(R, 0.0)[0] * R * KPC_M / 1e6, 0.0))


def kz_over_2pG(kz_ms2):
    return (kz_ms2 / ACC) * 1e-3 / (2 * math.pi * G_PC)


def qrho(rho_c, w):
    """Frozen proxy: rho_c(R=0,z=R_sun)/rho_c(R=R_sun,z=0) at the first unmasked cells (QW6's definition)."""
    gr = w.gr
    jR = int(np.searchsorted(gr.ze, R0)) - 1
    iR = int(np.searchsorted(gr.Re, R0)) - 1
    return float(rho_c[3, jR] / rho_c[iR, 3])


def quad_proxy(rho_c, w):
    """Normalised source quadrupole at R_sun: (plane - axis)/(plane + axis); 0 iff round."""
    gr = w.gr
    jR = int(np.searchsorted(gr.ze, R0)) - 1
    iR = int(np.searchsorted(gr.Re, R0)) - 1
    a, p = float(rho_c[3, jR]), float(rho_c[iR, 3])
    return (p - a) / (p + a) if (p + a) != 0 else float("nan")


def kz_rows():
    rows = []
    for line in open(KZ_FILE):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 8 or p[0] == "FeH":
            continue
        rows.append(dict(R_model=R0 - float(p[5]), K=float(p[6]), sig=float(p[7])))
    return rows


KZ_ROWS = kz_rows()


def kz_grade(field):
    c1 = c2 = 0.0
    dif = []
    for r in KZ_ROWS:
        km = kz_over_2pG(field.kz(r["R_model"], 1.1))
        c1 += ((km - r["K"]) / r["sig"]) ** 2
        c2 += ((km - r["K"]) / math.hypot(r["sig"], 0.05 * r["K"])) ** 2
        dif.append(km - r["K"])
    return dict(n=len(KZ_ROWS), chi2_E1=c1, chi2_E2=c2,
                chi2dof_E1=c1 / len(KZ_ROWS), chi2dof_E2=c2 / len(KZ_ROWS),
                mean=float(np.mean(dif)), rms=float(np.sqrt(np.mean(np.square(dif)))))


def desi_grade(field, footing):
    d = DESI["data"]
    R = np.array(d["R_kpc"])
    M = np.array(d["M_all_1e11"]) * 1e11
    sig = 0.5 * (np.array(d["err_lo"]) + np.array(d["err_hi"])) * 1e11
    Mm = np.array([R[i] * vc(field, R[i]) ** 2 / G for i in range(len(R))])
    A = float(np.sum(Mm * M / sig ** 2) / np.sum(Mm * Mm / sig ** 2))
    chi2 = float(np.sum(((A * Mm - M) / sig) ** 2))
    s80 = 0.5 * (d["M_lt80"]["sigma_lo"] + d["M_lt80"]["sigma_hi"]) * 1e11
    a0v, a0s = ANCHOR_A[footing]
    return dict(A_star=A, A_sigma=(A - a0v) / a0s, chi2=chi2, chi2dof=chi2 / (len(R) - 1),
                M80=Mm[-1], M80_sigma=(Mm[-1] - M80[0]) / M80[1], A_record=a0v, A_record_sigma=a0s,
                chi2dof_record=CHI2DOF_RECORD[footing], M_profile=Mm.tolist())


def row(field, rho_c, w, footing, tag):
    g = dict(tag=tag, footing=footing, a0_SI=A0SI[footing],
             q_rho=qrho(rho_c, w), quad=quad_proxy(rho_c, w),
             Kz_1p1=kz_over_2pG(field.kz(R0, 1.1)),
             Kz_2p0=kz_over_2pG(field.kz(R0, 2.0)),
             Vc={str(R): vc(field, R) for R in (R0, 20, 30, 40, 50, 60)},
             kz=kz_grade(field), desi=desi_grade(field, footing))
    g["Kz_d_err"] = (g["Kz_1p1"] - 66.4) / 2.2
    band = LFL1[footing]
    g["Vc_band_dev"] = {str(R): g["Vc"][str(R)] - band[R][0] if g["Vc"][str(R)] < band[R][0]
                        else (g["Vc"][str(R)] - band[R][1] if g["Vc"][str(R)] > band[R][1] else 0.0)
                        for R in band}
    g["gates"] = dict(
        G1_qrho=bool(0.80 <= g["q_rho"] <= 1.00),
        G2_kz=bool(abs(g["Kz_d_err"]) <= 2.0),
        G3_vc=bool(abs(g["Vc_band_dev"]["8.122"]) <= 5.0),
        G3_A=bool(abs(g["desi"]["A_sigma"]) <= 2.0),
        G3_M80=bool(abs(g["desi"]["M80_sigma"]) <= 2.0),
        G3_chi2=bool(g["desi"]["chi2dof"] <= 2.0 * g["desi"]["chi2dof_record"]),
    )
    g["verdict"] = ("PASS" if all((g["gates"]["G1_qrho"], g["gates"]["G2_kz"], g["gates"]["G3_vc"],
                                   g["gates"]["G3_A"], g["gates"]["G3_M80"], g["gates"]["G3_chi2"]))
                    else "FAIL")
    return g


def fmt_row(g):
    V = g["Vc"]
    return ("%-12s %-9s q=%.5f Kz=%7.2f d=%6.2f 43chi2=%7.1f A*=%.4f (%+.2f s) chi2dof=%.3f M80=%.2f (%+.2f s) "
            "Vc=" % (g["tag"], g["footing"], g["q_rho"], g["Kz_1p1"], g["Kz_d_err"], g["kz"]["chi2_E1"],
                     g["desi"]["A_star"], g["desi"]["A_sigma"], g["desi"]["chi2dof"],
                     g["desi"]["M80"] / 1e11, g["desi"]["M80_sigma"])
            + " ".join("%.1f" % V[str(R)] for R in (R0, 20, 30, 40, 50, 60)) + "  " + g["verdict"])

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
