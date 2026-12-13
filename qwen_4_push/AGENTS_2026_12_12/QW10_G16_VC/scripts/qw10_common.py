#!/usr/bin/env python3
"""QW10_G16_VC common machinery. Read-only imports of the record's own instruments; writes nothing outside the lane.

The grid, the census, the field solver and the frozen shapes are PSR1's and QW9's own committed code:
  closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py   (ee61cf9023)  -> Grid, census_density, solve
  qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/scripts/qw9_common.py         (5498a0cd31)  -> Working, Field, vc, kz_grade,
                                                                                             spherical_round, field_aqual_exact
The LFL1 band and its s axis are read from the sealed CFG553 file (MWB1's SEALED_SHA); the band's baryon recovery is
LFL1's own `baryon_profile` (closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py lines 64-69).

Units: kpc, Msun, km/s; g in (km/s)^2/kpc (PSR1's dPdR convention), G = 4.30091e-6 kpc (km/s)^2/Msun.
Conventions: a cell's Mc is M_phys/(4 pi); M(region) = 4 pi sum(Mc). Footings never pooled.

kappa = 1/2, 5.41 and L* FITTED. qwen_4_push wave 2026-12-12.
"""
import hashlib, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
QW9 = os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/scripts")
if QW9 not in sys.path:
    sys.path.insert(0, QW9)
import qw9_common as Q  # noqa: E402

G = Q.G
A0 = dict(Q.A0)
A0_SI = dict(Q.A0_SI)
R0 = Q.R0
KPC_M = Q.KPC_M
G_PC = Q.G_PC
MU = Q.MU

SEALED_REL = "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json"
SEALED_SHA = "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9"       # MWB1's SEALED_SHA
LFL1_REL = "closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md"
QW9_REL = "qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/QW9_G16P_SHAPE_results.json"
VAR = ["B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"]
GAS_NOM = 1.2e10          # MWB1 C7's census gas, Msun
CENSUS_STARS = 5.43e10    # cfg553_predictions.json settings.census_stars (MSTAR in CFG553)
FOOTS = ("canonical", "alt")


def rel(path):
    return os.path.relpath(path, REPO)


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def load_sealed():
    path = os.path.join(REPO, SEALED_REL)
    got = sha256(path)
    if got != SEALED_SHA:
        raise SystemExit("REFUSED: the sealed CFG553 file is not the pinned sha256 (%s)" % got[:16])
    return json.load(open(path))


def s_axis(d):
    return np.array(d["settings"]["s_list"], dtype=float)


def band_at_s(d, foot, s):
    """MWB1's own reading: linear interpolation of the sealed bands[...]["at_s"] array in s."""
    at = np.array(d["bands"][foot]["RMv"]["P2_Vc_R0"]["at_s"], dtype=float)
    return float(np.interp(s, s_axis(d), at)), at


# ------------------------------------------------------------------ the three kernels of the record
def nu_fn(kernel, g, a0):
    """MONO = the sealed CFG553 kernel 'nu_mono 1/(1-exp(-sqrt y))' (QW8_KERNEL_ATTR's K-ROUTEA);
    LC  = g^2/(a0+g) = g_N;  LQ = g^2 - g_N^2 = a0 g_N.  g and a0 in the same units."""
    g = np.maximum(np.asarray(g, dtype=float), 1e-300)
    if kernel == "MONO":
        return 1.0 / (1.0 - np.exp(-np.sqrt(g / a0)))
    if kernel == "LC":
        return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * a0 / g))
    if kernel == "LQ":
        return np.sqrt(1.0 + a0 / g)
    raise ValueError(kernel)


# ------------------------------------------------------------------ the LFL1 baryon recovery (lfl1_score.py lines 46-69, copied)
def nfw_M(M200, c, r):
    H0 = 67.7
    RHO = 3 * (H0 / 1e3) ** 2 / (8 * math.pi * G)
    r200 = (3 * M200 / (4 * math.pi * 200 * RHO)) ** (1 / 3)
    rs = r200 / c
    m = math.log(1 + c) - c / (1 + c)
    x = np.asarray(r, dtype=float) / rs
    return M200 * (np.log1p(x) - x / (1 + x)) / m


def recovered_baryon_profile(d, var):
    """LFL1's own recovery of the sealed census's effective enclosed mass: R V^2/G of (total NFW column - NFW halo)."""
    R2 = np.array(d["grids"]["P2_R"], dtype=float)
    N = d["predictions"]["footing_independent"]["NFW"][var]
    f = N["NFW_fit"]
    Vb2 = np.array(N["P2"]["Vc"], dtype=float) ** 2 - G * nfw_M(f["M200"], f["c"], R2) / R2
    Mb = np.maximum.accumulate(np.maximum(R2 * Vb2 / G, 0.0))
    return R2, Mb


def recovered_at(d, var, r):
    R2, Mb = recovered_baryon_profile(d, var)
    return float(np.interp(r, R2, Mb))


# ------------------------------------------------------------------ the record's grid quantities
def plane_g(w, r):
    """Newton plane field of the record's own baryons at radius r, z = 0: linear interpolation of PSR1's dPdR."""
    dR = w.solN["dPdR"]
    i = int(np.searchsorted(w.gr.Re, r)) - 1
    i = min(max(i, 0), w.gr.nR - 1)
    if i >= w.gr.nR - 1:
        return float(dR[-1, 0])
    x0, x1 = float(w.gr.Rc[i]), float(w.gr.Rc[i + 1])
    y0, y1 = float(dR[i, 0]), float(dR[i + 1, 0])
    return y0 + (y1 - y0) * (r - x0) / (x1 - x0)


def m_eff(w, r):
    """R g_plane(R)/G  [Msun]: the enclosed mass that sets V_c at R at fixed law (the plane/disc effective mass)."""
    return plane_g(w, r) * r * r / G


def vc_from_plane(w, r, mc_enclosed):
    """V_c^2 = R g_plane(R) + G M_c(<R)/R   [ (km/s)^2 ]."""
    return math.sqrt(max(r * plane_g(w, r) + G * mc_enclosed / r, 0.0))


def sph_round_field(w, footing, kernel, rr=None):
    """QW9's own spherical round construction (qw9_common.spherical_round lines 159-171) with the kernel selectable.

    M_c(s) = (nu_kernel(G M_b,sph(s)/s^2) - 1) M_b,sph(s);  rho_c = M_c/(4 pi s^2);
    total field = the record's exact baryon Newton field + the Newton field of the spherical rho_c.
    """
    if rr is None:
        rr = np.geomspace(0.02, 400.0, 6000)
    Mb_r = np.array([w.Mb_of_s(r) for r in rr])
    nu = nu_fn(kernel, G * Mb_r / rr ** 2, A0[footing])
    Mcum = (nu - 1.0) * Mb_r
    s = np.maximum(w.ss, rr[0])
    Mcell = np.interp(s, rr, Mcum)
    rho_c = Mcell / (4 * math.pi * s ** 2)
    fac = G * Mcell / s ** 3
    dR = w.solN["dPdR"] + fac * w.gr.Rc[:, None]
    dZ = w.solN["dPdz"] + fac * w.gr.zc[None, :]
    return rho_c, Q.Field(w, dR, dZ), dict(rr=rr, Mb=Mb_r, Mcum=Mcum, nu=nu)


def plane_round_vc(w, footing, kernel, rr=None):
    """CFG553's own RM-v recipe (cfg553_predict.py lines 122-124, 138-142) with the kernel selectable:
    M_c(r) = r^2 nu(g_plane) g_plane/G - M_enc,sph(r);  V_c^2(R) = R g_plane(R) + G M_c(<R)/R."""
    if rr is None:
        rr = np.geomspace(0.02, 400.0, 4000)
    g_pl = np.array([plane_g(w, r) for r in rr])
    Menc = np.array([w.Mb_of_s(r) for r in rr])
    nu = nu_fn(kernel, g_pl, A0[footing])
    Mc = rr ** 2 * nu * g_pl / G - Menc
    return (vc_from_plane(w, R0, float(np.interp(R0, rr, Mc))),
            float(np.interp(R0, rr, nu)), float(np.interp(R0, rr, Mc)))


def sph_round_vc_analytic(w, footing, kernel, rr=None):
    """The same spherical construction evaluated analytically (V^2 = R g_plane + G M_c(<R)/R), for the cross-check."""
    if rr is None:
        rr = np.geomspace(0.02, 400.0, 4000)
    Mb = np.array([w.Mb_of_s(r) for r in rr])
    nu = nu_fn(kernel, G * Mb / rr ** 2, A0[footing])
    Mc = (nu - 1.0) * Mb
    return vc_from_plane(w, R0, float(np.interp(R0, rr, Mc)))


def kz_of(field):
    return Q.kz_over_2pG(field.kz(R0, 1.1))


def vc_of(field):
    return Q.vc(field, R0)


def qrho_of(w, rho_c):
    return Q.qrho(rho_c, w)
