#!/usr/bin/env python3
"""QW6_G16_AXI2D shared machinery.

Read-only imports: closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/ (psr1_field.py, psr1_eval.py,
psr1_fields/, psr1_measured.csv, psr1_positions.csv), qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/ (the stored
1D member and its charge machinery via QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py, which reads RGK1 and
astra_63_push/compensated*.json), closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json, and
real_research/data/mw_kz11_bovyrix2013_table3.tsv.

Nothing here writes to the record. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
import csv, json, math, os, sys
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
import psr1_eval as PE   # noqa: E402

G = PF.G
ACC = PF.ACC
A0_SI = dict(PF.A0_SI)
A0 = dict(PF.A0)
R0 = PF.R0
MU = 198.0 / 1000.0            # kpc^-1 (MKV1 benchmark, 198/Mpc)
Z_REF = 1.1
M_MODEL = 6.681e10             # McMillan 2017 total baryon mass (census README: 6.681e10)
DESI = json.load(open(os.path.join(REPO, "closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json")))
KZ_FILE = os.path.join(REPO, "real_research/data/mw_kz11_bovyrix2013_table3.tsv")
LFL1_BANDS = {  # closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md section 4, km/s
    "canonical": {8.122: (217.6, 234.7), 20: (193.9, 204.8), 30: (184.7, 193.8),
                  40: (179.4, 188.0), 50: (176.1, 184.5), 60: (173.9, 182.1)},
    "alt": {8.122: (222.9, 240.0), 20: (200.9, 212.0), 30: (192.1, 201.5),
            40: (187.0, 195.9), 50: (183.8, 192.4), 60: (181.6, 190.1)},
}


def banner(txt):
    return "=" * 108 + "\n" + txt + "\n" + "=" * 108


def solve_fields(footing):
    """Record exact field (AQUAL) and Newton field on McMillan baryons, PSR1's grid/solver read-only."""
    gr = PF.Grid(2.0)
    rho, meta = PF.census_density("mcm")
    Mc = gr.cell_mass(rho)
    solN = PF.solve(gr, Mc)
    solL = PF.solve(gr, Mc, a0=A0[footing])
    return gr, rho, Mc, solN, solL, meta


def grid_volume(gr):
    return gr.Rc[:, None] * gr.dR[:, None] * gr.dz[None, :]


def phantom_density(gr, rho, solL, solN=None):
    """rho_ph = lap(Phi_AQUAL - Phi_N)/(4 pi G) on PSR1's finite-volume grid: the record phantom density
    whose Newtonian field added to the baryons reproduces the exact AQUAL field (control C1)."""
    oneR = np.ones_like(gr.AR); oneZ = np.ones_like(gr.AZ)
    A, bR, bZ = gr.matrix(oneR, oneZ, np.ones(gr.nz), np.ones(gr.nR))
    V = grid_volume(gr)
    if solN is None:
        Mc = gr.cell_mass(rho); solN = PF.solve(gr, Mc)
    dphi = (solL["Phi"] - solN["Phi"]).ravel()
    Mph = (A @ dphi).reshape(gr.nR, gr.nz) / (4 * math.pi * G)
    mask = np.zeros_like(Mph, bool); mask[3:-10, 3:-10] = True
    return np.where(mask, Mph / V, 0.0), V, mask


def smooth(gr, rho_ph, V, mu=MU):
    """(-lap + mu^2) rho_c = mu^2 rho_ph, finite-volume, Neumann symmetry, Dirichlet outer faces."""
    oneR = np.ones_like(gr.AR); oneZ = np.ones_like(gr.AZ)
    A, bR, bZ = gr.matrix(oneR, oneZ, np.ones(gr.nz), np.ones(gr.nR))
    D = sparse.diags((mu ** 2 * V).ravel()) - A
    rhs = (mu ** 2 * V * rho_ph).ravel()
    return splu(D.tocsc()).solve(rhs).reshape(gr.nR, gr.nz)


def newton_field(gr, rho_x, V):
    """Newtonian field of the density rho_x on the same grid (signed dPhi/dR, dPhi/dz)."""
    Mcell = rho_x * V
    sol = PF.solve(gr, Mcell)
    return sol["dPdR"], sol["dPdz"]


class Field:
    """Signed total force on PSR1's cell grid: g_R, g_z (m/s^2; negative toward the centre / the plane for z>0)."""
    def __init__(self, gr, gR, gz):
        self.gr = gr
        self.R = gr.Rc.copy()
        self.z = np.concatenate([[0.0], gr.zc])
        gRm = -gR * ACC
        gzm = -gz * ACC
        self.gR = np.concatenate([gRm[:, :1], gRm], axis=1)
        self.gz = np.concatenate([np.zeros_like(gzm[:, :1]), gzm], axis=1)
        self.iR = RegularGridInterpolator((self.R, self.z), self.gR)
        self.iz = RegularGridInterpolator((self.R, self.z), self.gz)

    def at(self, R, z):
        p = np.array([[min(max(R, self.R[0]), self.R[-1]), min(max(z, 0.0), self.z[-1])]])
        return float(self.iR(p)[0]), float(self.iz(p)[0])

    def kz(self, R, z):
        return -self.at(R, z)[1]


def vc_km_s(field, R):
    gR, _ = field.at(R, 0.0)
    return math.sqrt(max(-gR * (R * 3.0856775814913673e19) / 1e6, 0.0))


def kz_over_2pG(kz_ms2):
    """K_z [m/s^2] -> K_z/(2 pi G) [Msun/pc^2]: code (km/s)^2/kpc = K/ACC; x 1e-3/(2 pi G_pc)."""
    G_pc = 4.30091e-3
    return (kz_ms2 / ACC) * 1e-3 / (2 * math.pi * G_pc)


def load_kz():
    rows = []
    with open(KZ_FILE) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8 or p[0] == "FeH":
                continue
            rows.append(dict(R_model=R0 - float(p[5]), K=float(p[6]), sig=float(p[7]),
                             Kz2=float(p[3])))
    return rows


def kz_grade(field, rows):
    chi1 = chi2 = 0.0
    dif = []
    for r in rows:
        km = kz_over_2pG(field.kz(r["R_model"], Z_REF))
        chi1 += ((km - r["K"]) / r["sig"]) ** 2
        sig2 = math.hypot(r["sig"], 0.05 * r["K"])
        chi2 += ((km - r["K"]) / sig2) ** 2
        dif.append(km - r["K"])
    n = len(rows)
    return dict(n=n, chi2_E1=chi1, chi2_E2=chi2, chi2dof_E1=chi1 / n, chi2dof_E2=chi2 / n,
                mean_diff=float(np.mean(dif)), rms_diff=float(np.sqrt(np.mean(np.square(dif)))))


def pulsar_rows():
    pos = {}
    with open(os.path.join(PSR1, "psr1_positions.csv")) as fh:
        for r in csv.DictReader(fh):
            pos[(r["compilation"], r["name"])] = r
    out = []
    with open(os.path.join(PSR1, "psr1_measured.csv")) as fh:
        for r in csv.DictReader(fh):
            k = (r["compilation"], r["name"])
            if k not in pos:
                continue
            p = pos[k]
            out.append(dict(compilation=r["compilation"], name=r["name"], a=float(r["a_m_s2"]),
                            l=float(p["l_deg"]), b=float(p["b_deg"]), d=float(p["d_kpc"]),
                            sigma=float(p["sigma_m_s2"]), kept=int(p["kept"])))
    return out


class _MirrorZ:
    """Interpolator wrapper for the meridional half-plane: |z| in, g_z sign flipped below the plane."""
    def __init__(self, f, flip=False):
        self.f = f; self.flip = flip
    def __call__(self, p):
        p = np.atleast_2d(np.asarray(p, float))
        q = np.column_stack([p[:, 0], np.abs(p[:, 1])])
        v = self.f(q)
        return (-v if self.flip else v).reshape(-1, 1)


def field_dict_for_eval(field):
    """The dict psr1_eval.delta_a expects; z<0 uses the mirror symmetry (g_R even, g_z odd)."""
    return dict(iR=_MirrorZ(field.iR, False), iz=_MirrorZ(field.iz, True))


def pulsar_grade(field):
    rows = pulsar_rows()
    F = field_dict_for_eval(field)
    vals = []
    for r in rows:
        if r["kept"] != 1:
            continue
        res = PE.delta_a(F, r["l"], r["b"], r["d"])
        if not res.get("covered"):
            continue
        z = (r["a"] - res["dalos"]) / r["sigma"]
        vals.append(dict(name=r["name"], compilation=r["compilation"], a=r["a"],
                         pred=res["dalos"], sigma=r["sigma"], z=z))
    n = len(vals)
    chi2 = sum(v["z"] ** 2 for v in vals)
    return dict(n=n, chi2=chi2, chi2_N=chi2 / n if n else float("nan"),
                rms=math.sqrt(chi2 / n) if n else float("nan"),
                max_abs_z=max((abs(v["z"]) for v in vals), default=float("nan")),
                n_kept=sum(1 for r in rows if r["kept"] == 1), rows=vals)


def desi_grade(field, footing):
    data = DESI["data"]
    R = np.array(data["R_kpc"]); M = np.array(data["M_all_1e11"]) * 1e11
    sig = 0.5 * (np.array(data["err_lo"]) + np.array(data["err_hi"])) * 1e11
    Mm = np.array([R[i] * vc_km_s(field, R[i]) ** 2 / G for i in range(len(R))])
    A = float(np.sum(Mm * M / sig ** 2) / np.sum(Mm * Mm / sig ** 2))
    chi2 = float(np.sum(((A * Mm - M) / sig) ** 2))
    chi2dof = chi2 / (len(R) - 1)
    M80 = float(Mm[-1])
    sig80 = 0.5 * (DESI["data"]["M_lt80"]["sigma_lo"] + DESI["data"]["M_lt80"]["sigma_hi"]) * 1e11
    return dict(A_star=A, chi2=chi2, chi2dof=chi2dof, M80=M80,
                M80_sigma=(M80 - DESI["data"]["M_lt80"]["value"] * 1e11) / sig80,
                M_model_1e11=Mm.tolist(), A_record=DESI["fit"][footing]["A"],
                A_record_sigma=0.5 * (DESI["fit"][footing]["A68"][1] - DESI["fit"][footing]["A68"][0]),
                chi2dof_record=DESI["fit"][footing]["chi2dof"])


def qrho(field, rho_c, gr):
    """Frozen proxy: carrier density at (R=0,z=R0) / carrier density at (R=R0,z=0), evaluated at the first
    unmasked grid cells (R=0.15, z=0.018 kpc); the grid approximation is reported in DEPARTURES."""
    jR = int(np.searchsorted(gr.ze, R0)) - 1
    return float(rho_c[3, jR] / rho_c[int(np.searchsorted(gr.Re, R0)) - 1, 3])

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
