#!/usr/bin/env python3
"""QW9_G16P_SHAPE common machinery (read-only record imports; writes nothing to the record).

Grid, baryon census and the field solver are PSR1's (`closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/`,
ee61cf9023) read-only: `mcm` = McMillan 2017, the census the record's G16 exact field used. The K_z table is
real_research/data/mw_kz11_bovyrix2013_table3.tsv (f33d4e86a9); the DESI DR2 III anchors are DW1's
dw1_results.json (21748e1d74); the LFL1 bands are closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md
(8085f60556); mu = 198/Mpc is MKV1 (4db2d43d33).

Conventions: kpc, Msun, (km/s). G = 4.30091e-6 kpc (km/s)^2/Msun; ACC = (km/s)^2/kpc -> m/s^2.
A cell's `Mc` is M_phys/(4 pi) (PSR1's 2-pi-omitted convention): M(region) = 4 pi sum(Mc over the region).
Footings never pooled: canonical a0 = 9.360324825027975e-11, alt = 1.1312035414413022e-10 m/s^2.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
PSR1 = os.path.join(REPO, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations")
sys.path.insert(0, PSR1)
import psr1_field as PF  # noqa: E402

G = PF.G
ACC = PF.ACC
A0 = dict(PF.A0)
A0_SI = dict(PF.A0_SI)
R0 = PF.R0
KPC_M = PF.KPC_M
MU = 198.0 / 1000.0            # kpc^-1, MKV1's 198/Mpc
G_PC = 4.30091e-3
DESI = json.load(open(os.path.join(REPO, "closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json")))
KZ_FILE = os.path.join(REPO, "real_research/data/mw_kz11_bovyrix2013_table3.tsv")
LFL1 = {  # LFL1 RESULT.md section 4, km/s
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


# ------------------------------------------------------------------ the two law forms, frozen (QW7D section 2a)
def law_g(gN, a0, form):
    """|g| from |g_N|: LC = g^2/(a0+g) = g_N; LQ = g^2 - g_N^2 = a0 g_N."""
    gN = np.maximum(gN, 1e-300)
    if form == "LC":
        return 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0))
    return np.sqrt(gN * gN + a0 * gN)


def law_nu(gN, a0, form):
    return law_g(gN, a0, form) / np.maximum(gN, 1e-300)


# ------------------------------------------------------------------ grid + census + Newton field
class Working:
    def __init__(self, f=2.0):
        self.f = f
        self.gr = PF.Grid(f)
        self.rho, self.meta = PF.census_density("mcm")
        self.Mc = self.gr.cell_mass(self.rho)
        self.V = self.gr.Rc[:, None] * self.gr.dR[:, None] * self.gr.dz[None, :]
        self.Mb = 4 * math.pi * float(np.sum(self.Mc))
        self.solN = PF.solve(self.gr, self.Mc)
        self.Amat, self.bR, self.bZ = self.gr.matrix(
            np.ones_like(self.gr.AR), np.ones_like(self.gr.AZ), np.ones(self.gr.nz), np.ones(self.gr.nR))
        self.ss = np.sqrt(self.gr.Rc[:, None] ** 2 + self.gr.zc[None, :] ** 2)
        order = np.argsort(self.ss.ravel())
        self.sorted_s = self.ss.ravel()[order]
        self.cum_m = np.cumsum(self.Mc.ravel()[order])

    def Mb_of_s(self, r):
        """Spherical enclosed baryon mass [Msun] at radius s; 4 pi sum of the 2-pi-omitted cell masses."""
        return 4 * math.pi * float(np.interp(r, self.sorted_s, self.cum_m))

    def div_flux(self, FR, FZ):
        ARf = self.gr.Re[:, None] * self.gr.dz[None, :]
        AZf = (self.gr.Rc * self.gr.dR)[:, None] * np.ones((1, self.gr.nz + 1))
        return (ARf[1:, :] * FR[1:, :] - ARf[:-1, :] * FR[:-1, :]
                + AZf[:, 1:] * FZ[:, 1:] - AZf[:, :-1] * FZ[:, :-1]) / self.V


# ------------------------------------------------------------------ R1: the record's zero-parameter 2D carrier (M1)
def phantom_aqual(w, footing, law_off=False):
    """rho_ph = lap(Phi_AQUAL - Phi_N)/(4 pi G) on PSR1's grid (QW6's C1 construction); the exact AQUAL field too.

    law_off uses a0 x 1e-8 (not exactly 0, which would divide by zero in PSR1's mu_law); the phantom is
    linear in a0 at small a0, so the residual is the expected 1e-8 of the live scale (K1).
    """
    gr = w.gr
    a0 = A0[footing] * 1e-8 if law_off else A0[footing]
    solA = PF.solve(gr, w.Mc, a0=a0)
    dphi = (solA["Phi"] - w.solN["Phi"]).ravel()
    Mph = (w.Amat @ dphi).reshape(gr.nR, gr.nz) / (4 * math.pi * G)
    mask = np.zeros_like(Mph, bool)
    mask[3:-10, 3:-10] = True
    rho_ph = np.where(mask, Mph / w.V, 0.0)
    return rho_ph, solA


def smooth_m1(w, rho_ph, mu=MU):
    """(-lap + mu^2) rho_c = mu^2 rho_ph, finite volume; Neumann symmetry at R=0,z=0, Dirichlet outer faces."""
    D = sparse.diags((mu ** 2 * w.V).ravel()) - w.Amat
    rhs = (mu ** 2 * w.V * rho_ph).ravel()
    lu = splu(D.tocsc())
    rho_c = lu.solve(rhs).reshape(w.gr.nR, w.gr.nz)
    resid = float(np.linalg.norm(D @ rho_c.ravel() - rhs) / np.linalg.norm(rhs))
    return rho_c, resid


class Field:
    """Signed total force on PSR1's cell grid; g_R, g_z in m/s^2 (negative toward the centre / the plane for z>0)."""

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


def field_newton_total(w, rho_c):
    """Total Newton field of baryons + carrier (PF.solve's own monopole BC at the outer faces)."""
    sol = PF.solve(w.gr, w.Mc + rho_c * w.V)
    return Field(w, sol["dPdR"], sol["dPdz"])


def field_aqual_exact(w, footing):
    """S1: the record's exact AQUAL field (PSR1's solver), the row's printed exact-field reading."""
    sol = PF.solve(w.gr, w.Mc, a0=A0[footing])
    return Field(w, sol["dPdR"], sol["dPdz"]), sol


# ------------------------------------------------------------------ R2/R3: the round continuation
def spherical_round(w, footing, form, rr=None):
    """M_c(s) = (nu_form(G M_b(s)/s^2) - 1) M_b(s); rho_c = M_c/(4 pi s^2); force = baryon Newton + G M_c(s)/s^2 radial."""
    if rr is None:
        rr = np.geomspace(0.02, 400.0, 6000)
    Mb_r = np.array([w.Mb_of_s(r) for r in rr])
    Mcum = (law_nu(G * Mb_r / rr ** 2, A0[footing], form) - 1.0) * Mb_r
    s = np.maximum(w.ss, rr[0])
    Mcell = np.interp(s, rr, Mcum)
    rho_c = Mcell / (4 * math.pi * s ** 2)
    fac = G * Mcell / s ** 3
    dR = w.solN["dPdR"] + fac * w.gr.Rc[:, None]
    dZ = w.solN["dPdz"] + fac * w.gr.zc[None, :]
    return rho_c, Field(w, dR, dZ), dict(rr=rr, Mb=Mb_r, Mcum=Mcum)


# ------------------------------------------------------------------ the frozen row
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


def kz_over_2pG(kz_ms2):
    return (kz_ms2 / ACC) * 1e-3 / (2 * math.pi * G_PC)


def vc(field, R):
    return math.sqrt(max(-field.at(R, 0.0)[0] * R * KPC_M / 1e6, 0.0))


def kz_grade(field):
    c1 = c2 = 0.0
    dif = []
    for r in KZ_ROWS:
        km = kz_over_2pG(field.kz(r["R_model"], 1.1))
        c1 += ((km - r["K"]) / r["sig"]) ** 2
        c2 += ((km - r["K"]) / math.hypot(r["sig"], 0.05 * r["K"])) ** 2
        dif.append(km - r["K"])
    return dict(n=len(KZ_ROWS), chi2_E1=c1, chi2_E2=c2, chi2dof_E1=c1 / len(KZ_ROWS),
                chi2dof_E2=c2 / len(KZ_ROWS), mean=float(np.mean(dif)), rms=float(np.sqrt(np.mean(np.square(dif)))))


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
    g = dict(tag=tag, footing=footing, a0_SI=A0_SI[footing],
             q_rho=qrho(rho_c, w), quad=quad_proxy(rho_c, w),
             Kz_1p1=kz_over_2pG(field.kz(R0, 1.1)), Kz_2p0=kz_over_2pG(field.kz(R0, 2.0)),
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
        G4_A=bool(abs(g["desi"]["A_sigma"]) <= 2.0),
        G5_M80=bool(abs(g["desi"]["M80_sigma"]) <= 2.0),
        G6_chi2=bool(g["desi"]["chi2dof"] <= 2.0 * g["desi"]["chi2dof_record"]),
    )
    g["gates_fired"] = [k for k, v in g["gates"].items() if not v]
    g["verdict"] = "PASS" if not g["gates_fired"] else "FAIL"
    g["kill_qrho"] = bool(g["q_rho"] < 0.70)
    return g


def fmt_row(g):
    V = g["Vc"]
    return ("%-14s %-9s q=%.5f Kz=%7.2f d=%6.2f 43chi2=%7.1f A*=%.4f (%+.2f s) chi2dof=%.3f M80=%.2f (%+.2f s) "
            "Vc=" % (g["tag"], g["footing"], g["q_rho"], g["Kz_1p1"], g["Kz_d_err"], g["kz"]["chi2_E1"],
                     g["desi"]["A_star"], g["desi"]["A_sigma"], g["desi"]["chi2dof"],
                     g["desi"]["M80"] / 1e11, g["desi"]["M80_sigma"])
            + " ".join("%.1f" % V[str(R)] for R in (R0, 20, 30, 40, 50, 60)) + "  " + g["verdict"])


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
