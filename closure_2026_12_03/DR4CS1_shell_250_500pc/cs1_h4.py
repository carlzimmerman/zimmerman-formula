#!/usr/bin/env python3
"""DR4CS1 H4: the companion template by injection (FROZEN_CRITERIA.md section 1; draft section 3.4, frozen by reference).

Source distribution, FIXED BY THE CRITERIA (section 1), not changed here:
  period log-normal, mean log10(P / day) 5.03, width 2.28 (Raghavan et al. 2010); mass ratio flat in 0.1-1; companion
  fraction 0.46 for primaries >= 0.8 Msun and 0.27 below 0.6 Msun (Winters et al. 2019), linear in between.

Detector model (this lane's; every item marked PROVISIONAL in cs1_h4.json and DEPARTURES.md):
  * orbit: e = 0 for P < 12 d, else uniform in [0, 0.9); isotropic orientation, uniform phase. An inner companion of a wide-binary
    component exists only if its relative semi-major axis is below s / 3 (s = the pair's projected separation; dynamical
    stability), otherwise the star has no inner companion.
  * light: the builder's mass-luminosity relation (wide_binary_pipeline.MG_of_mass) for both stars, extended below 0.232 Msun by
    M_G = 11.1 + 4.8 ln(0.232 / M) to 0.075 Msun; darker companions emit nothing. Unresolved (rho < 1.2 arcsec): Gaia sees the
    PHOTOCENTRE, whose orbit is the relative orbit times (beta - B), beta = L2 / (L1 + L2) in G, B = M2 / (M1 + M2); the
    star's G brightens by 2.5 log10(1 + L2 / L1). Resolved (rho >= 1.2 arcsec): the visible star moves with its own reflex
    orbit (factor -B), no blend; if the companion has G < 20 the pair is removed by the frozen triple search (cut 13).
    0.15 <= rho < 1.2 arcsec with Delta G < 4: removed by ipd_frac_multi_peak <= 2 (cut 8, approximated).
  * astrometry: 70 epochs uniform over DR4's 66-month baseline, random along-scan angles; a 4-parameter linear model (position
    and proper motion; parallax not modelled) is fitted along scan to the DR4 epochs and, separately, to the epochs inside DR3's
    34 months. The DR4 fit's proper motion is the photocentre's added motion (the visible star's added velocity is that x 4.74 d);
    the DR4-minus-DR3 fitted motion feeds DR4PMA1's S; the DR4 residual variance var feeds RUWE:
        RUWE^2 = RUWE_0^2 + var / sigma_eff(G)^2,   sigma_eff(G) = c_R x sigma_mu,DR4(G) x 5.5 yr,
    sigma_mu,DR4(G) the field's median per-axis DR4 proper-motion error at G, c_R one constant per G band (CR_EDGES) calibrated on
    the 250 pc FIELD (fraction of field stars with RUWE >= 1.4 in that band; no velocity). RUWE_0 (no companion) is Gaussian per
    0.5-mag G bin with mean
    and width from the field's 5 % and 25 % RUWE quantiles.
  * multiple-star tables (cuts 11/12): approximated by an astrometric detection threshold var / sigma_eff^2 > D_N, D_N
    calibrated so that the template reproduces the fraction of 250 pc candidate-pair components (cuts 1, 2, 4, 7, 8 by
    themselves) listed in DR4's astrometric multiple-star tables (non-velocity; DEPARTURES).
  * S (Q3): S = | (mu_DR4 - mu_DR3)_orbit / (sigma_DR3(G) sqrt(k)) + N(0, 1)_2 |, k and sigma_DR3 from the field tables.
  * over-luminosity (Q2): M_G - ridge = delta_0 + Delta M_G(blend), delta_0 Gaussian per 0.1-mag colour bin from the field's
    faint-side quantiles (75 %, 95 %) of M_G - ridge.
  * Q4 (VET1) is not modelled: a random star-level veto at the 250 pc catalogue's rate (it changes no mean excess).
H4 (frozen reading of draft 3.4, "keep the surviving companions' reflex velocities"): the photocentre velocities only, masses
unchanged. H4+ (information, never in a word): also each companion's mass in the wide orbit's true mass and the blended
photometry in the builder's mass.

The mocks are the lane's per-pair mocks (cs1_mocks.mock_obs; identity checked) with the companion velocities added; the
statistics are the lane harness's gamma-hat fit (cs1_harness.gamma_fit, both footings) and DP8's weighted r_b (cs1_harness.rb_stat).
Excess = statistic(H0 + H4) - statistic(H0) on the same mock pairs, same noise, same bootstrap seed (paired).

  python3 -I -B cs1_h4.py --calibrate                 (c_R, D_N from non-velocity 250 pc data; writes cs1_h4_calib.json)
  python3 -I -B cs1_h4.py --run250 [--R 32]           (250 pc pairs: validation (cs1_h4_validation.json) and R / C1 / C2 excess)
  python3 -I -B cs1_h4.py --runshell [--R 32]         (a 250-500 pc mock shell population from cs1_shell_popmocks)
  python3 -I -B cs1_h4.py --catalog NONVEL.csv --stage-a A.npz --corr C.npz --tables T.npz --out PRED.json   (S7, the shell)
kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_field as CF  # noqa: E402  (socket guard; tables)
import cs1_harness as H  # noqa: E402  (frozen fit, DP8 r_b, hash checks)
import cs1_mocks as M  # noqa: E402  (per-pair mocks)
nz = M.nz
wbp = H.wbp
REPO = CF.REPO
SCR = CF.SCR
G, MSUN, KAU = H.G, H.MSUN, H.KAU
FOOTS = ("canonical", "alt")

# ---------------------------------------------------------------- fixed by the criteria, section 1
LOGP_MU, LOGP_SD = 5.03, 2.28
Q_LO, Q_HI = 0.1, 1.0
F_HI, F_LO, M_HI, M_LO = 0.46, 0.27, 0.8, 0.6
# ---------------------------------------------------------------- PROVISIONAL detector model (DEPARTURES.md)
T4_YR, T3_YR, NT = 66.0 / 12.0, 34.0 / 12.0, 70
E_MAX, P_CIRC_D = 0.9, 12.0
RHO_RES, RHO_IPD, DG_IPD, G_TRIPLE = 1.2, 0.15, 4.0, 20.0
STAB = 1.0 / 3.0
M_MLR_LO, MLR_SLOPE, M_DARK = 0.232, 4.8, 0.075
OVERLUM = CF.OVERLUM
H4_SEED0 = 20261203300          # companion draws of realisation k (the criteria fix 20261203000 + k for the mock skies)
CAL_SEED = 20261203399
CR_EDGES = np.array([0.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 99.0])   # G bands of the RUWE-scale calibration
ASTRO_TABLES = ("nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro", "nss_acceleration_astro_supp",
                "nss_multiple_orbits", "nss_multiple_orbits_supp", "nss_masses", "bh_two_body_orbit", "nss_vim_fl")
TABLES250 = os.path.join(HERE, "cs1_field_250pc_tables.npz")
CALIB = os.path.join(HERE, "cs1_h4_calib.json")
MEAS = {  # measured 250 pc numbers (information only; never used to tune anything)
    "ruwe_top_minus_bottom_rb": (0.100, 0.024, "DR4HC1 H2 / DR4BT1: top RUWE third minus cleanest third, weighted r_b DD"),
    "cut12_removed_minus_registered_rb": (0.097, 0.034, "DR4HC1 H4: NSS-removed pairs minus the registered catalogue"),
    "R_rb_excess": (0.041, 0.009, "registered sample, measured minus Newton + noise (DR4BT1 B2)"),
    "R_gamma_excess_canonical": (0.1335, 0.044, "1.1375 - 1.004 (DR4BT1)"), "R_gamma_excess_alt": (0.1505, 0.046, "1.1525 - 1.002"),
    "strict_rb_excess": (0.010, 0.016, "DR4BT1 strict set (cleanest third, not over-luminous; the C1 planning set)")}


def dep_hashes():
    """sha256 of the code this run imported (the lane's shared modules are written by a sibling session; recorded so that a
    later edit of them is visible)."""
    names = ("cs1_h4.py", "cs1_field.py", "cs1_harness.py", "cs1_mocks.py", "cs1_shell_popmocks.py")
    return {nm: CF.sha256(os.path.join(HERE, nm)) for nm in names if os.path.exists(os.path.join(HERE, nm))}


def P_(out):
    def P(s=""):
        print(s, flush=True); out.append(s)
    return P


# ================================================================ star-level model
def mg_of_mass_ext(m):
    m = np.asarray(m, float)
    out = wbp.MG_of_mass(np.maximum(m, M_MLR_LO))
    low = m < M_MLR_LO
    out = np.where(low, wbp.MG_of_mass(M_MLR_LO) + MLR_SLOPE * np.log(M_MLR_LO / np.maximum(m, 1e-6)), out)
    return np.where(m < M_DARK, np.inf, out)


def comp_fraction(m):
    return np.interp(m, [M_LO, M_HI], [F_LO, F_HI])


def draw_companions(Mv, s_au, rng, force=None):
    """one draw per star (the same calls for every star, so streams stay aligned). force: None, or bool array (True = this
    star gets a companion whatever the fraction says; used by the G-veto twin)."""
    n = len(Mv)
    u = rng.random(n)
    logP = rng.normal(LOGP_MU, LOGP_SD, n)
    q = rng.uniform(Q_LO, Q_HI, n)
    e = rng.uniform(0, E_MAX, n)
    ci = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    Pd = 10 ** logP
    e = np.where(Pd < P_CIRC_D, 0.0, e)
    Pyr = Pd / 365.25
    a = (Pyr ** 2 * Mv * (1 + q)) ** (1 / 3)                        # AU (relative orbit)
    has = (u < comp_fraction(Mv)) if force is None else force.copy()
    stab = np.ones(n, bool) if s_au is None else a < STAB * s_au
    has &= stab
    return dict(has=has, q=q, Mc=q * Mv, Pyr=Pyr, a=a, e=e, ci=ci, Om=Om, om=om, M0=M0, stab_cut=(~stab).sum())


def relative_orbit_fit(C, idx, rng):
    """for stars idx (with companions): the relative orbit (units of a, on the sky) sampled at NT epochs over DR4's baseline,
    fitted along scan. Returns var (residual variance per epoch), pm4 (E, N), pm3 (E, N) in units of a per yr, and the
    projected separation at mid-baseline (units of a)."""
    n = len(idx)
    if n == 0:
        z = np.zeros(0)
        return z, np.zeros((0, 2)), np.zeros((0, 2)), z
    e, ci, Om, om, M0, Pyr = (C[k][idx] for k in ("e", "ci", "Om", "om", "M0", "Pyr"))
    si = np.sqrt(1 - ci ** 2)
    A = np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci
    B = np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci
    F = -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci
    Gt = -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci
    t = rng.uniform(0, T4_YR, (n, NT)); psi = rng.uniform(0, np.pi, (n, NT))

    def pos(tt):
        Mm = M0[:, None] + 2 * np.pi * tt / Pyr[:, None]
        E = Mm + e[:, None] * np.sin(Mm)
        for _ in range(40):
            E = E - (E - e[:, None] * np.sin(E) - Mm) / (1 - e[:, None] * np.cos(E))
        X = np.cos(E) - e[:, None]; Y = np.sqrt(1 - e[:, None] ** 2) * np.sin(E)
        north = A[:, None] * X + F[:, None] * Y
        east = B[:, None] * X + Gt[:, None] * Y
        return east, north
    east, north = pos(t)
    w = east * np.sin(psi) + north * np.cos(psi)

    def fit(mask, tc):
        X = np.stack([np.sin(psi), np.cos(psi), (t - tc) * np.sin(psi), (t - tc) * np.cos(psi)], -1) * mask[..., None]
        Nm = np.einsum("nki,nkj->nij", X, X) + 1e-12 * np.eye(4)
        b = np.einsum("nki,nk->ni", X, w * mask)
        p = np.linalg.solve(Nm, b[..., None])[..., 0]
        res = (w - np.einsum("nki,ni->nk", X, p)) * mask
        dof = np.maximum(mask.sum(1) - 4, 1)
        return p, (res ** 2).sum(1) / dof
    p4, var4 = fit(np.ones_like(t), T4_YR / 2)
    m3 = (t < T3_YR).astype(float)
    p3, _ = fit(m3, T3_YR / 2)
    em, nm = pos(np.full((n, 1), T4_YR / 2))
    return var4, p4[:, [2, 3]], p3[:, [2, 3]], np.hypot(em[:, 0], nm[:, 0])


class Model:
    """the field tables (cs1_field) turned into the template's single-star distributions and threshold lookups."""

    def __init__(self, tables_path, calib=None):
        self.T = CF.load_tables(tables_path)
        T = self.T
        q = T["ruwe_single"]["q"]                                 # (gbins, 5): Q05 Q25 Q50 Q75 Q95
        sig = np.maximum((q[:, 1] - q[:, 0]) / 0.9707, 1e-3)
        self.ru_g = T["ruwe_single"]["gbin"]; self.ru_mu = q[:, 1] + 0.6745 * sig; self.ru_sig = sig
        oq = T["overlum"]["q"]
        osig = np.maximum((oq[:, 4] - oq[:, 3]) / 0.9707, 0.02)
        self.ov_c = T["overlum"]["cbin"]; self.ov_mu = oq[:, 3] - 0.6745 * osig; self.ov_sig = osig
        self.spm4_g, self.spm4 = T["dr4_spm"]
        self.spm3_g, self.spm3 = T["dr3_spm"]
        kk, kv, kgk, kgv = T["k"]
        self.k_g, self.k_v = kgk, kgv / (2 * np.log(2))
        self.c_R = None if calib is None else calib["c_R"]
        self.D_N = None if calib is None else calib["D_N"]

    @staticmethod
    def _bylut(keys, vals, x):
        keys = np.asarray(keys); vals = np.asarray(vals)
        j = np.searchsorted(keys, x)
        j = np.clip(j, 0, len(keys) - 1)
        jm = np.clip(j - 1, 0, len(keys) - 1)
        pick = np.where(np.abs(keys[jm] - x) < np.abs(keys[j] - x), jm, j)
        return vals[pick]

    def gbin(self, Gm):
        return np.clip(np.floor((Gm - CF.G_LO) / CF.GBIN).astype(int), 0, int(round((CF.G_HI - CF.G_LO) / CF.GBIN)) - 1)

    def ruwe0(self, Gm, z):
        g = self.gbin(Gm)
        return self._bylut(self.ru_g, self.ru_mu, g) + self._bylut(self.ru_g, self.ru_sig, g) * z

    def delta0(self, col, z):
        NCR = int(round((CF.C_HI - CF.C_LO) / CF.RIDGE_CBIN))
        c = np.clip(np.floor((np.nan_to_num(col, nan=1.5) - CF.C_LO) / CF.RIDGE_CBIN).astype(int), 0, NCR - 1)
        return self._bylut(self.ov_c, self.ov_mu, c) + self._bylut(self.ov_c, self.ov_sig, c) * z

    def sig_eff(self, Gm, c_R=None):
        """c_R: a number, or a list with one value per G band of CR_EDGES (calibrated band by band on the field)."""
        c = self.c_R if c_R is None else c_R
        if np.ndim(c) > 0:
            c = np.asarray(c, float)[np.clip(np.searchsorted(CR_EDGES, Gm, "right") - 1, 0, len(CR_EDGES) - 2)]
        return c * self._bylut(self.spm4_g, self.spm4, self.gbin(Gm)) * T4_YR

    def s3k(self, Gm):
        kg = np.clip(np.floor((Gm - 3.0) / CF.FRAME_GBIN).astype(int), 0, int((21.5 - 3.0) / CF.FRAME_GBIN))
        return self._bylut(self.spm3_g, self.spm3, self.gbin(Gm)) * np.sqrt(self._bylut(self.k_g, self.k_v, kg))

    def thresholds(self, Gm, col, d):
        T = self.T
        iG, iC, iD, _ = CF.raw_bins(Gm, col, d, T["drange"])
        return T["Q1_thr"][T["cmap"][iG, iC, iD]], T["Q3T"][T["cmap3"][iG, iC, iD]]


def star_response(mod, Mv, Gv, colv, dv, s_au, rng, force=None, c_R=None, D_N=None, keep_var=False):
    """the template on one set of visible stars. Returns per-star arrays: RUWE, S, Delta M_G (blend), delta_0, added velocity
    (km/s, E and N; photocentre's DR4-fitted motion), flags (cut 7 / 8 / 13 failed, multiple-star detection), Q1 / Q2 / Q3 pass,
    and the companion's mass where it is unresolved or resolved-faint (H4+)."""
    n = len(Mv)
    C = draw_companions(Mv, s_au, rng, force)
    zr, zo, zs = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal((n, 2))
    idx = np.flatnonzero(C["has"])
    var_u, pm4_u, pm3_u, proj = relative_orbit_fit(C, idx, rng)
    MGv = Gv - 5 * np.log10(dv / 10.0)
    Mc = C["Mc"][idx]
    MGc = mg_of_mass_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    beta = lr / (1 + lr)
    Bf = C["q"][idx] / (1 + C["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dv[idx] / 10.0), np.inf)
    a_mas = C["a"][idx] * 1000.0 / dv[idx]                                   # relative semi-major axis, mas
    rho = a_mas * proj / 1000.0                                              # arcsec at mid-baseline
    resolved = rho >= RHO_RES
    fac = np.where(resolved, -Bf, beta - Bf)
    dMG_c = np.where(resolved, 0.0, -2.5 * np.log10(1 + lr))
    ipd = (rho >= RHO_IPD) & (rho < RHO_RES) & (G2 - Gv[idx] < DG_IPD)
    cut13 = resolved & (G2 < G_TRIPLE)
    var = np.zeros(n); dmu4 = np.zeros((n, 2)); dmu43 = np.zeros((n, 2)); dMG = np.zeros(n)
    var[idx] = var_u * (a_mas * fac) ** 2
    dmu4[idx] = pm4_u * (a_mas * fac)[:, None]                               # mas/yr
    dmu43[idx] = (pm4_u - pm3_u) * (a_mas * fac)[:, None]
    dMG[idx] = dMG_c
    f_ipd = np.zeros(n, bool); f_ipd[idx] = ipd
    f_13 = np.zeros(n, bool); f_13[idx] = cut13
    Gb = Gv + dMG
    exc = var / mod.sig_eff(Gb, c_R) ** 2
    ruwe = np.sqrt(mod.ruwe0(Gb, zr) ** 2 + exc)
    D = mod.D_N if D_N is None else D_N
    nss = exc > D if D is not None else np.zeros(n, bool)
    S = np.hypot(dmu43[:, 0] / mod.s3k(Gb) + zs[:, 0], dmu43[:, 1] / mod.s3k(Gb) + zs[:, 1])
    d0 = mod.delta0(colv, zo)
    out = dict(has=C["has"], ruwe=ruwe, S=S, dMG=dMG, delta0=d0, exc=exc, nss=nss, f7=ruwe >= 1.4, f8=f_ipd, f13=f_13,
               vE=4.74047 * dmu4[:, 0] * dv / 1000.0, vN=4.74047 * dmu4[:, 1] * dv / 1000.0, Gb=Gb, Mc=np.where(C["has"], C["Mc"], 0.0),
               stab_cut=int(C["stab_cut"]))
    if mod.c_R is not None or c_R is not None:
        thr1, thr3 = mod.thresholds(Gb, colv, dv)
        out.update(Q1=ruwe <= thr1, Q2=(d0 + dMG) >= -OVERLUM, Q3=S <= thr3, thr1=thr1, thr3=thr3)
    if keep_var:
        out["var"] = var
    return out


# ================================================================ calibration of c_R and D_N (non-velocity 250 pc data)
def calibrate():
    t0 = time.time(); OUT = []; P = P_(OUT)
    P("DR4CS1 cs1_h4.py --calibrate: the template's two detector constants from non-velocity 250 pc data (no velocity read).")
    mod = Model(TABLES250)
    B = CF.load_base(cols=("source_id", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "b",
                           "ra", "dec"))
    F = np.load(os.path.join(CF.EXT4, "stage_F.npz"))
    a, b = F["a"], F["b"]
    keep6, _ = CF.candidate_cut_flow(B, a, b, dist_range=None)
    cand = np.unique(np.concatenate([B["source_id"][a[keep6]], B["source_id"][b[keep6]]]))
    with np.errstate(divide="ignore", invalid="ignore"):
        d = 1000.0 / B["parallax"]
        base = (d < 250) & (np.abs(B["b"]) > 15) & (B["phot_g_mean_mag"] < 17) & (B["parallax"] / B["parallax_error"] >= 40) & (B["ipd_frac_multi_peak"] <= 2)
    fld = base & ~np.isin(B["source_id"], cand)
    rng = np.random.default_rng(CAL_SEED)
    pick = rng.choice(np.flatnonzero(fld), 300_000, replace=False)
    Gm = B["phot_g_mean_mag"][pick].astype(float); col = B["bp_rp"][pick].astype(float); dd = d[pick]
    Mv = wbp.mass_of_MG(Gm - 5 * np.log10(dd / 10))
    f_obs = float(np.mean(B["ruwe"][fld] >= 1.4))
    P(f"[c_R] field-like stars d < 250 pc, cuts 1, 2, 4, 8 by themselves, not a candidate component: {int(fld.sum())}; "
      f"observed fraction RUWE >= 1.4: {f_obs:.5f}")
    r = star_response(mod, Mv, Gm, col, dd, None, np.random.default_rng(CAL_SEED + 1), c_R=1.0, D_N=np.inf, keep_var=True)
    ok8 = ~r["f8"]
    zr = np.random.default_rng(CAL_SEED + 2).standard_normal(len(Gm))
    r0 = mod.ruwe0(r["Gb"], zr)
    grid = np.logspace(-1.0, 2.5, 701)
    fm = np.array([np.mean(np.sqrt(r0[ok8] ** 2 + r["var"][ok8] / mod.sig_eff(r["Gb"][ok8], c) ** 2) >= 1.4) for c in grid])
    j = int(np.argmin(np.abs(fm - f_obs)))
    c_one = float(grid[j])
    P(f"[c_R] one constant: template fraction RUWE >= 1.4 (cut 8 survivors) at c_R: " + ", ".join(f"{grid[i]:.2f}: {fm[i]:.4f}" for i in (0, 100, 200, 300, 400, 500, 600, 700)))
    P(f"[c_R] one constant would be c_R = {c_one:.3f} (template {fm[j]:.5f} vs field {f_obs:.5f}); companions drawn {int(r['has'].sum())} of {len(Gm)} "
      f"({r['has'].mean():.3f}); nominal c_R = 3 sqrt(70 / 24) = 5.1 if UWE were per CCD with 9 independent CCDs per transit")
    # band by band (the RUWE response per unit wobble is not the same at every G; one constant per G band of CR_EDGES)
    c_R = []
    Gf = B["phot_g_mean_mag"][fld]; Rf = B["ruwe"][fld]
    for lo, hi in zip(CR_EDGES[:-1], CR_EDGES[1:]):
        mf = (Gf >= lo) & (Gf < hi); mm = ok8 & (r["Gb"] >= lo) & (r["Gb"] < hi)
        fo = float(np.mean(Rf[mf] >= 1.4))
        fb = np.array([np.mean(np.sqrt(r0[mm] ** 2 + r["var"][mm] / (c * mod.sig_eff(r["Gb"][mm], 1.0)) ** 2) >= 1.4) for c in grid])
        jb = int(np.argmin(np.abs(fb - fo)))
        c_R.append(float(grid[jb]))
        P(f"[c_R] G {lo:g}-{hi:g}: field {fo:.4f} (n {int(mf.sum())}), template {fb[jb]:.4f} at c_R {grid[jb]:.3f}"
          + ("  (at the grid edge: the template cannot reach the field value)" if jb in (0, len(grid) - 1) else ""))
    ruwe_m = np.sqrt(r0 ** 2 + r["var"] / mod.sig_eff(r["Gb"], c_R) ** 2)
    P(f"[c_R] all G with the band constants: template {np.mean(ruwe_m[ok8] >= 1.4):.5f} vs field {f_obs:.5f}")
    rows = []
    for lo in (4, 8, 10, 12, 14, 16):
        hi = lo + 2 if lo < 16 else 17
        mf = fld & (B["phot_g_mean_mag"] >= lo) & (B["phot_g_mean_mag"] < hi)
        mm = ok8 & (Gm >= lo) & (Gm < hi)
        rows.append((lo, hi, float(np.mean(B["ruwe"][mf] >= 1.4)), float(np.mean(ruwe_m[mm] >= 1.4))))
    P("[c_R] check by G (field / template fraction RUWE >= 1.4): " + "; ".join(f"G {a_}-{b_}: {x:.4f} / {y:.4f}" for a_, b_, x, y in rows))
    # model field Q1 failure (information): the field's own is 1 - q_R by construction
    thr1, thr3 = mod.thresholds(r["Gb"], col, dd)
    fld7 = ok8 & (ruwe_m < 1.4)
    P(f"[c_R] information: template field stars failing Q1 at q_R {np.mean(ruwe_m[fld7] > thr1[fld7]):.4f} (the real field fails "
      f"{1 - mod.T['q_R']:.3f} by construction)")
    # D_N: candidate-pair components in the multiple-star superset
    sup = np.load(os.path.join(CF.REL, "G5_superset_ids.npz"))["source_id"]
    from astropy.io import fits
    astro = set(); allt = set(); bytab = {}
    for nm in sorted(os.listdir(os.path.join(CF.EXT4, "nss_ids"))):
        if not nm.endswith("_ids.fits"):
            continue
        dd_ = fits.getdata(os.path.join(CF.EXT4, "nss_ids", nm))
        ids = set(int(x) for x in dd_["source_id"])
        tab = nm[:-9]
        allt |= ids; bytab[tab] = ids
        if tab in ASTRO_TABLES:
            astro |= ids
    ia, ib = a[keep6], b[keep6]
    dpair = 0.5 * (d[ia] + d[ib])
    s_au = 1000.0 / B["parallax"][ia] * CF.ang_sep_arcsec(B["ra"][ia], B["dec"][ia], B["ra"][ib], B["dec"][ib])
    comp = np.concatenate([ia, ib]); sc = np.concatenate([s_au, s_au]); dp = np.concatenate([dpair, dpair])
    with np.errstate(invalid="ignore"):
        okc = (dp < 250) & (np.abs(B["b"][comp]) > 15) & (B["phot_g_mean_mag"][comp] < 17) & \
              (B["parallax"][comp] / B["parallax_error"][comp] >= 40) & (B["ruwe"][comp] < 1.4) & (B["ipd_frac_multi_peak"][comp] <= 2)
    okc &= np.isin(B["source_id"][comp], sup)
    cs = comp[okc]; scs = sc[okc]
    lst = np.isin(B["source_id"][cs], np.array(sorted(astro), np.int64))
    lst_all = np.isin(B["source_id"][cs], np.array(sorted(allt), np.int64))
    fN = float(lst.mean()); fN_all = float(lst_all.mean())
    P(f"[D_N] candidate-pair components (cut-6 survivors, pair d < 250 pc), cuts 1, 2, 4, 7, 8 by themselves, in the multiple-star "
      f"superset: {len(cs)}; in an astrometric table ({', '.join(ASTRO_TABLES)}): {int(lst.sum())} ({fN:.5f}); in any table {int(lst_all.sum())} ({fN_all:.5f})")
    Gc = B["phot_g_mean_mag"][cs].astype(float); colc = B["bp_rp"][cs].astype(float); dc = d[cs]
    Mc_ = wbp.mass_of_MG(Gc - 5 * np.log10(dc / 10))
    reps = []
    for rep in range(4):
        rc = star_response(mod, Mc_, Gc, colc, dc, scs, np.random.default_rng(CAL_SEED + 10 + rep), c_R=c_R, D_N=np.inf)
        keepc = ~rc["f7"] & ~rc["f8"] & ~rc["f13"]
        reps.append((rc, keepc))
    exc_all = np.concatenate([rc["exc"][k] for rc, k in reps])
    Dg = np.logspace(-4, 3, 1401)
    fD = np.array([np.mean(exc_all > x) for x in Dg])
    jD = int(np.argmin(np.abs(fD - fN)))
    D_N = float(Dg[jD])
    jA = int(np.argmin(np.abs(fD - fN_all)))
    P(f"[D_N] D_N = {D_N:.4g} (template detected fraction {fD[jD]:.5f} vs {fN:.5f}); matching any-table {fN_all:.5f} would need "
      f"D_N = {Dg[jA]:.4g} (information)")
    # information checks: template RUWE >= 1.4 among candidate components (cuts 1, 2, 4, 8) vs observed; S > 3 of detected
    with np.errstate(invalid="ignore"):
        okc8 = (dp < 250) & (np.abs(B["b"][comp]) > 15) & (B["phot_g_mean_mag"][comp] < 17) & \
               (B["parallax"][comp] / B["parallax_error"][comp] >= 40) & (B["ipd_frac_multi_peak"][comp] <= 2)
    c8 = comp[okc8]
    rc8 = star_response(mod, wbp.mass_of_MG(B["phot_g_mean_mag"][c8].astype(float) - 5 * np.log10(d[c8] / 10)),
                        B["phot_g_mean_mag"][c8].astype(float), B["bp_rp"][c8].astype(float), d[c8], sc[okc8],
                        np.random.default_rng(CAL_SEED + 20), c_R=c_R, D_N=D_N)
    k8 = ~rc8["f8"] & ~rc8["f13"]
    P(f"[check] candidate components (cuts 1, 2, 4, 8): observed RUWE >= 1.4 {np.mean(B['ruwe'][c8] >= 1.4):.4f}; template "
      f"{np.mean(rc8['ruwe'][k8] >= 1.4):.4f} (inner companions truncated at s / 3)")
    det = np.concatenate([rc["exc"][k] > D_N for rc, k in reps]); Sd = np.concatenate([rc["S"][k] for rc, k in reps])
    P(f"[check] template P(S > 3 | detected) {np.mean(Sd[det] > 3):.3f}, P(S > 3 | not detected) {np.mean(Sd[~det] > 3):.3f} "
      f"(DR4PMA1 measured 0.488 for stars in any table, 0.120 for G-matched field)")
    res = dict(c_R=c_R, c_R_edges=CR_EDGES.tolist(), c_R_one_constant=c_one, D_N=D_N, D_N_any_table=float(Dg[jA]), f_ruwe14_field=f_obs, f_ruwe14_template=float(fm[j]),
               f_astro_tables=fN, f_any_table=fN_all, n_cal_field=int(len(Gm)), n_cal_components=int(len(cs)),
               by_G=[dict(G=[a_, b_], field=x, template=y) for a_, b_, x, y in rows],
               S3_detected=float(np.mean(Sd[det] > 3)), S3_not_detected=float(np.mean(Sd[~det] > 3)),
               components_ruwe14=dict(observed=float(np.mean(B["ruwe"][c8] >= 1.4)), template=float(np.mean(rc8["ruwe"][k8] >= 1.4))),
               tables=CF.rel(TABLES250), tables_sha256=CF.sha256(TABLES250), astro_tables=list(ASTRO_TABLES), code_sha256=dep_hashes())
    json.dump(res, open(CALIB, "w"), indent=1)
    P(f"[done] {time.time() - t0:.0f} s -> {CF.rel(CALIB)}")
    open(os.path.join(HERE, "cs1_h4_calib.out"), "w").write("\n".join(OUT) + "\n")
    return res


# ================================================================ per-pair forward model
def mock_obs_add(c, star, L1, L2, oi, pool, z1, z2, persp, dmuE_add, dmuN_add, Mt_add=None, dG1=None, dG2=None):
    """cs1_mocks.mock_obs (fpm 1, no boost) with an added relative proper motion (star 1 minus star 2, mas/yr) and, for H4+, an
    added true mass (Msun) and blended magnitudes. Identity with cs1_mocks.mock_obs is checked when every addition is zero."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] + c["M2_msun"] + (0.0 if Mt_add is None else Mt_add)
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    n1 = np.einsum("nij,nj->ni", L1, z1)
    n2 = np.einsum("nij,nj->ni", L2, z2)
    p = 1000.0 / d
    p1, p2 = p + n1[:, 0], p + n2[:, 0]
    if persp is not None:
        mE, mN, rv = persp
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
        thr = (s * 1e3 / 206264.806) / d
        dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
        dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1] + dmuE_add
    dN = dmuN + n1[:, 2] - n2[:, 2] + dmuN_add
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    g1 = star["phot_g_mean_mag1"] + (0.0 if dG1 is None else dG1)
    g2 = star["phot_g_mean_mag2"] + (0.0 if dG2 is None else dG2)
    M1 = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return sk, vt, gN


GL = {}


def realisation(k):
    c, star, pool, mod, sp = GL["c"], GL["star"], GL["pool"], GL["mod"], GL["sp"]
    n = len(c["sep_kAU"])
    rng = np.random.default_rng(M.SEED0 + k)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n))
    zv = rng.standard_normal((n, 3))
    persp = M.systemic_draw(c["l_gal"], c["b_gal"], c["d_pc"], zv)
    crng = np.random.default_rng(H4_SEED0 + k)
    s_au = c["sep_kAU"] * 1e3
    r1 = star_response(mod, c["M1_msun"], sp["G1"], sp["col1"], c["d_pc"], s_au, crng)
    r2 = star_response(mod, c["M2_msun"], sp["G2"], sp["col2"], c["d_pc"], s_au, crng)
    q4 = (crng.random(n) >= GL["p_veto"]) & (crng.random(n) >= GL["p_veto"])
    kfac = 4.74047 * c["d_pc"] / 1000
    addE, addN = (r1["vE"] - r2["vE"]) / kfac, (r1["vN"] - r2["vN"]) / kfac
    sk, vt0, gN0 = mock_obs_add(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, persp, 0.0, 0.0)
    out = {"ident": None}
    if k == 0:
        skr, vtr, gNr = M.mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, persp=persp)
        out["ident"] = bool(np.array_equal(sk, skr) and np.array_equal(vt0, vtr) and np.array_equal(gN0, gNr))
    _, vt4, _ = mock_obs_add(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, persp, addE, addN)
    blend1 = np.where(r1["f13"] | (r1["dMG"] == 0), 0.0, r1["dMG"]); blend2 = np.where(r2["f13"] | (r2["dMG"] == 0), 0.0, r2["dMG"])
    skp, vtp, gNp = mock_obs_add(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, persp, addE, addN,
                                 Mt_add=r1["Mc"] + r2["Mc"], dG1=blend1, dG2=blend2)
    reg = ~(r1["f7"] | r2["f7"] | r1["f8"] | r2["f8"] | r1["f13"] | r2["f13"])
    R = reg & ~(r1["nss"] | r2["nss"])
    nssrem = reg & (r1["nss"] | r2["nss"])
    C1 = R & r1["Q1"] & r2["Q1"] & r1["Q2"] & r2["Q2"]
    C2 = C1 & r1["Q3"] & r2["Q3"] & q4
    rmax = np.fmax(r1["ruwe"], r2["ruwe"])
    e1, e2 = np.quantile(rmax[R], [1 / 3, 2 / 3])
    top, bot = R & (rmax > e2), R & (rmax <= e1)
    sets = dict(R=R, C1=C1, C2=C2, top=top, bottom=bot, nss_removed=nssrem)
    res = dict(ident=out["ident"], n={kk: int(v.sum()) for kk, v in sets.items()}, rb={}, gamma={}, rbp={}, gammap={},
               comp=dict(frac_star=float(np.mean(np.concatenate([r1["has"], r2["has"]]))),
                         frac_star_R=float(np.mean(np.concatenate([r1["has"][R], r2["has"][R]]))),
                         frac_star_C1=float(np.mean(np.concatenate([r1["has"][C1], r2["has"][C1]]))) if C1.any() else float("nan"),
                         frac_star_C2=float(np.mean(np.concatenate([r1["has"][C2], r2["has"][C2]]))) if C2.any() else float("nan"),
                         removed_7=int((r1["f7"] | r2["f7"]).sum()), removed_8=int((r1["f8"] | r2["f8"]).sum()),
                         removed_13=int((r1["f13"] | r2["f13"]).sum()), stab_cut=r1["stab_cut"] + r2["stab_cut"],
                         frac_R_dv_gt_50ms=float(np.mean(np.hypot(addE, addN)[R] * kfac[R] > 0.05)),
                         dv_med_R_nonzero=float(np.median((np.hypot(addE, addN) * kfac)[R & (np.hypot(addE, addN) > 0)]))))
    for sn, m in sets.items():
        a0 = H.rb_stat(sk, vt0, m)["wmean"]; a4 = H.rb_stat(sk, vt4, m)["wmean"]
        res["rb"][sn] = (a4 - a0, a0, a4)
        if sn in ("R", "C1", "C2"):
            res["gamma"][sn] = {}
            for f in FOOTS:
                fs = H4_SEED0 + 5000 + 10 * k
                g0 = H.gamma_fit(gN0, vt0, f, np.random.default_rng(fs), m)[0]
                g4 = H.gamma_fit(gN0, vt4, f, np.random.default_rng(fs), m)[0]
                res["gamma"][sn][f] = (g4 - g0, g0, g4)
            if sn == "R":
                ap = H.rb_stat(skp, vtp, m)["wmean"]
                res["rbp"][sn] = ap - a0
                res["gammap"][sn] = {}
                for f in FOOTS:
                    fs = H4_SEED0 + 5000 + 10 * k
                    g0 = H.gamma_fit(gN0, vt0, f, np.random.default_rng(fs), m)[0]
                    gp = H.gamma_fit(gNp, vtp, f, np.random.default_rng(fs), m)[0]
                    res["gammap"][sn][f] = gp - g0
    return res


def _ms(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return dict(mean=float(np.mean(v)), sd=float(np.std(v, ddof=1)) if len(v) > 1 else 0.0, n=int(len(v)),
                sem=float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else 0.0)


def run_pairs(c, star, sp, mod, R, nproc, p_veto, label, P):
    pool = nz.orbit_pool(nz.NPOOL, np.random.default_rng(M.POOL_SEED))
    GL.update(c=c, star=star, sp=sp, mod=mod, pool=pool, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), p_veto=p_veto)
    t0 = time.time()
    if nproc > 1:
        with mp.get_context("fork").Pool(nproc) as pp:
            raw = pp.map(realisation, range(R))
    else:
        raw = [realisation(k) for k in range(R)]
    P(f"[{label}] {R} realisations in {time.time() - t0:.0f} s; identity of the zero-addition mock with cs1_mocks.mock_obs: {raw[0]['ident']}")
    agg = dict(n={sn: _ms([r["n"][sn] for r in raw]) for sn in raw[0]["n"]},
               rb={sn: _ms([r["rb"][sn][0] for r in raw]) for sn in raw[0]["rb"]},
               rb_newton={sn: _ms([r["rb"][sn][1] for r in raw]) for sn in raw[0]["rb"]},
               gamma={sn: {f: _ms([r["gamma"][sn][f][0] for r in raw]) for f in FOOTS} for sn in raw[0]["gamma"]},
               gamma_newton={sn: {f: _ms([r["gamma"][sn][f][1] for r in raw]) for f in FOOTS} for sn in raw[0]["gamma"]},
               rb_plus={"R": _ms([r["rbp"]["R"] for r in raw])},
               gamma_plus={"R": {f: _ms([r["gammap"]["R"][f] for r in raw]) for f in FOOTS}},
               comp={k_: _ms([r["comp"][k_] for r in raw]) for k_ in raw[0]["comp"]},
               dd_ruwe=_ms([r["rb"]["top"][0] - r["rb"]["bottom"][0] for r in raw]),
               dd_nss=_ms([r["rb"]["nss_removed"][0] - r["rb"]["R"][0] for r in raw]),
               ident=raw[0]["ident"])
    return agg, raw


def print_agg(agg, label, P):
    P(f"[{label}] mean pair counts: " + ", ".join(f"{k} {v['mean']:.0f}" for k, v in agg["n"].items()))
    cm = agg["comp"]
    P(f"[{label}] stars with an inner companion: all {cm['frac_star']['mean']:.3f}, R {cm['frac_star_R']['mean']:.3f}, "
      f"C1 {cm['frac_star_C1']['mean']:.3f}, C2 {cm['frac_star_C2']['mean']:.3f}; pairs removed by template cut 7 "
      f"{cm['removed_7']['mean']:.0f}, cut 8 {cm['removed_8']['mean']:.0f}, cut 13 {cm['removed_13']['mean']:.0f}; R pairs with an added relative "
      f"velocity > 50 m/s {cm['frac_R_dv_gt_50ms']['mean']:.3f}; median added relative velocity where nonzero {cm['dv_med_R_nonzero']['mean'] * 1e3:.0f} m/s")
    for sn in ("R", "C1", "C2"):
        rb = agg["rb"][sn]; g = agg["gamma"][sn]
        P(f"[{label}] H4 excess on top of Newton, {sn}: weighted r_b {rb['mean']:+.4f} (realisation SD {rb['sd']:.4f}); gamma-hat "
          f"canonical {g['canonical']['mean']:+.4f} (SD {g['canonical']['sd']:.4f}), alt {g['alt']['mean']:+.4f} (SD {g['alt']['sd']:.4f})")
    P(f"[{label}] H4+ (information: + companion mass in the orbit, blended photometry in the builder's mass), R: r_b "
      f"{agg['rb_plus']['R']['mean']:+.4f}, gamma canonical {agg['gamma_plus']['R']['canonical']['mean']:+.4f}, alt "
      f"{agg['gamma_plus']['R']['alt']['mean']:+.4f}")
    for sn in ("top", "bottom", "nss_removed"):
        rb = agg["rb"][sn]
        P(f"[{label}] H4 r_b excess, {sn}: {rb['mean']:+.4f} (SD {rb['sd']:.4f})")


def star_props_250(c):
    """non-velocity per-star properties of the 250 pc catalogue (G, BP-RP) from the base extract."""
    B = CF.load_base(cols=("source_id", "phot_g_mean_mag", "bp_rp"))
    sid = B["source_id"]; o = np.argsort(sid)
    sp = {}
    for t, x in (("1", c["source_id1"]), ("2", c["source_id2"])):
        kk = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[kk] == x)
        sp["G" + t] = B["phot_g_mean_mag"][kk].astype(float); sp["col" + t] = B["bp_rp"][kk].astype(float)
    return sp


def p_veto_250():
    cat = CF.read_pair_ids(CF.CAT250)
    sids = np.concatenate([cat["source_id1"], cat["source_id2"]])
    v1, v2, _ = CF.vet1_flags(sids)
    return float(np.mean(v1 | v2))


def run250(R, nproc):
    OUT = []; P = P_(OUT)
    calib = json.load(open(CALIB))
    mod = Model(TABLES250, calib)
    P(f"DR4CS1 cs1_h4.py --run250: H4 on the 250 pc catalogue's own pairs (non-velocity columns and star errors only). c_R by G band {[round(x, 2) for x in calib['c_R']]}, "
      f"D_N {calib['D_N']:.4g}, q_R {mod.T['q_R']:.3f}. kappa = 1/2 FITTED; footings never pooled.")
    c = M.read_cols(CF.CAT250, M.NONVEL_COLS)
    star = M.load_star_errors(os.path.join(CF.EXT4, "stage_A.npz"), os.path.join(CF.EXT4, "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
    sp = star_props_250(c)
    pv = p_veto_250()
    P(f"[inputs] {len(c['sep_kAU'])} pairs; star-level VET1 veto rate (Q4 stand-in) {pv:.4f}")
    agg, raw = run_pairs(c, star, sp, mod, R, nproc, pv, "250pc", P)
    print_agg(agg, "250pc", P)
    # validation (frozen rule: reproduce in SIGN; reading: the realisation mean > 0 at >= 2 standard errors)
    v1, v2 = agg["dd_ruwe"], agg["dd_nss"]
    z1, z2 = v1["mean"] / max(v1["sem"], 1e-12), v2["mean"] / max(v2["sem"], 1e-12)
    ok1, ok2 = (v1["mean"] > 0) and z1 >= 2, (v2["mean"] > 0) and z2 >= 2
    word = "PASS" if (ok1 and ok2) else "FAIL"
    P(f"[validation] RUWE thirds (top minus bottom, H4 r_b excess): {v1['mean']:+.4f} +- {v1['sem']:.4f} (SEM over {v1['n']}; z {z1:+.1f}); "
      f"measured +0.100 +- 0.024 (information): {'sign reproduced' if ok1 else 'NOT reproduced'}")
    P(f"[validation] cut-12 positive control (template-detected pairs minus R): {v2['mean']:+.4f} +- {v2['sem']:.4f} (z {z2:+.1f}); "
      f"measured +0.097 +- 0.034 (information): {'sign reproduced' if ok2 else 'NOT reproduced'}")
    P(f"[validation] H4 VALIDATION: {word}")
    val = dict(word=word, rule="frozen (draft 3.4 / criteria 3): reproduce in sign DR4BT1's RUWE-tercile ordering of r_b (top third above bottom) "
               "and DR4HC1's positive control (pairs removed by cut 12 above the rest); not tuned to amplitudes. Reading (DEPARTURES): sign "
               "reproduced = mean over realisations > 0 by >= 2 standard errors of the mean",
               ruwe_thirds=dict(pred=v1, z=z1, ok=ok1, measured=MEAS["ruwe_top_minus_bottom_rb"]),
               cut12_control=dict(pred=v2, z=z2, ok=ok2, measured=MEAS["cut12_removed_minus_registered_rb"]),
               predicted_vs_measured_info=dict(R_rb=(agg["rb"]["R"]["mean"], MEAS["R_rb_excess"]),
                                               R_gamma_canonical=(agg["gamma"]["R"]["canonical"]["mean"], MEAS["R_gamma_excess_canonical"]),
                                               R_gamma_alt=(agg["gamma"]["R"]["alt"]["mean"], MEAS["R_gamma_excess_alt"]),
                                               C1_rb=(agg["rb"]["C1"]["mean"], MEAS["strict_rb_excess"]),
                                               top_rb=agg["rb"]["top"]["mean"], bottom_rb=agg["rb"]["bottom"]["mean"], nss_removed_rb=agg["rb"]["nss_removed"]["mean"]),
               R=R, calib=dict(c_R=calib["c_R"], D_N=calib["D_N"]), tables_sha256=CF.sha256(TABLES250), identity=agg["ident"],
               calib_sha256=CF.sha256(CALIB), code_sha256=dep_hashes())
    json.dump(val, open(os.path.join(HERE, "cs1_h4_validation.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "cs1_h4_run250.out"), "w").write("\n".join(OUT) + "\n")
    return agg, val


def shell_population(seed=20261203350):
    """one mock 250-500 pc shell catalogue from the lane's planning population (cs1_shell_popmocks: the pipeline's population
    model, 225-540 pc, DR4 error tables x 0.92, the builder's modelled cuts), non-velocity columns and star errors only; colours
    from the 250 pc catalogue's median BP-RP at the star's absolute magnitude (non-velocity)."""
    import cs1_shell_popmocks as SP
    rng = np.random.default_rng(seed)
    T = SP.shell_draw(SP.N_DRAW, rng)
    o = SP.observe(T, "H0_f1.0")
    cat, star = o["cat"], o["star"]
    c = {k: np.asarray(cat[k]) for k in M.NONVEL_COLS}
    return c, star


def colour_of_MG():
    cat = CF.read_pair_ids(CF.CAT250)
    B = CF.load_base(cols=("source_id", "phot_g_mean_mag", "bp_rp", "parallax"))
    sid = B["source_id"]; o = np.argsort(sid)
    kk = o[np.searchsorted(sid[o], np.concatenate([cat["source_id1"], cat["source_id2"]]))]
    MG = B["phot_g_mean_mag"][kk] + 5 * np.log10(B["parallax"][kk] / 100.0); col = B["bp_rp"][kk]
    ok = np.isfinite(MG) & np.isfinite(col)
    edges = np.arange(0.0, 14.01, 0.25); cen, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = ok & (MG >= lo) & (MG < hi)
        if m.sum() >= 10:
            cen.append(0.5 * (lo + hi)); med.append(float(np.median(col[m])))
    return np.array(cen), np.array(med)


def runshell(R, nproc):
    OUT = []; P = P_(OUT)
    calib = json.load(open(CALIB))
    mod = Model(TABLES250, calib)
    P("DR4CS1 cs1_h4.py --runshell: H4 on a mock 250-500 pc shell population (cs1_shell_popmocks' planning population, one draw, "
      "non-velocity columns and star errors). The shell's own field tables do not exist yet (they come after the fetch, criteria S5); "
      "this run uses the 250 pc field tables at the same G and colour, distance bin clipped to 225-250 pc (PROVISIONAL stand-in).")
    c, star = shell_population()
    cen, med = colour_of_MG()
    sp = {}
    for t in "12":
        Gt = star["phot_g_mean_mag" + t]
        MG = Gt - 5 * np.log10(c["d_pc"] / 10)
        sp["G" + t] = Gt; sp["col" + t] = np.interp(MG, cen, med)
    pv = p_veto_250()
    P(f"[inputs] {len(c['sep_kAU'])} mock shell pairs, d {c['d_pc'].min():.0f}-{c['d_pc'].max():.0f} pc, median M_tot "
      f"{np.median(c['M1_msun'] + c['M2_msun']):.2f}; Q4 stand-in veto rate {pv:.4f}")
    agg, raw = run_pairs(c, star, sp, mod, R, nproc, pv, "shell", P)
    print_agg(agg, "shell", P)
    open(os.path.join(HERE, "cs1_h4_runshell.out"), "w").write("\n".join(OUT) + "\n")
    return agg


def scorer_block(agg, validated):
    """the layout cs1_score.py reads as PR["H4"]: {validated, set: {footing: {gamma, rb}}} (mean predicted excess; r_b is the same
    number under both footings)."""
    out = {"validated": bool(validated)}
    for sn in ("R", "C1", "C2"):
        out[sn] = {f: dict(gamma=agg["gamma"][sn][f]["mean"], rb=agg["rb"][sn]["mean"],
                           gamma_sd=agg["gamma"][sn][f]["sd"], rb_sd=agg["rb"][sn]["sd"]) for f in FOOTS}
    return out


def write_predictions(a250, ashell, val, R):
    calib = json.load(open(CALIB))

    def block(agg):
        return {sn: dict(rb=agg["rb"][sn], gamma=agg["gamma"][sn], gamma_newton_mock=agg["gamma_newton"][sn],
                         rb_newton_mock=agg["rb_newton"][sn], n_pairs=agg["n"][sn]) for sn in ("R", "C1", "C2")}
    out = dict(lane="DR4CS1", what="H4 companion template: predicted excess on top of Newton (statistic(H0 + H4) - statistic(H0), paired mocks)",
               note="kappa = 1/2 FITTED; footings never pooled; nothing adopted; r_b is footing-free, gamma-hat per footing",
               source_distribution=dict(logP_mu=LOGP_MU, logP_sd=LOGP_SD, q=[Q_LO, Q_HI], f_ge_0p8=F_HI, f_lt_0p6=F_LO, linear_between=True,
                                        basis="FROZEN_CRITERIA.md section 1 (Raghavan et al. 2010; Winters et al. 2019)"),
               provisional_model=dict(T4_yr=T4_YR, T3_yr=T3_YR, epochs=NT, e="0 for P < 12 d, else U(0, 0.9)", stability="a < s/3",
                                      mlr="pipeline MG_of_mass; below 0.232 Msun M_G = 11.1 + 4.8 ln(0.232/M); dark below 0.075",
                                      photocentre="unresolved (rho < 1.2 arcsec): (beta - B) x relative orbit; resolved: -B (reflex)",
                                      cut8="0.15 <= rho < 1.2 arcsec and Delta G < 4", cut13="rho >= 1.2 arcsec and G_comp < 20",
                                      ruwe="RUWE^2 = RUWE_0^2 + var / (c_R sigma_mu,DR4(G) x 5.5 yr)^2", c_R=calib["c_R"],
                                      nss="var / sigma_eff^2 > D_N", D_N=calib["D_N"], q4="random at the 250 pc VET1 star rate",
                                      parallax_not_fitted=True),
               validation=dict(word=val["word"], file="cs1_h4_validation.json"),
               H4={"250pc": block(a250), "shell_250_500_planning": block(ashell)},
               scorer_H4={"250pc": scorer_block(a250, val["word"] == "PASS"),
                          "shell_250_500_planning": scorer_block(ashell, val["word"] == "PASS")},
               H4plus_information={"250pc": dict(rb=a250["rb_plus"]["R"], gamma=a250["gamma_plus"]["R"]),
                                   "shell_250_500_planning": dict(rb=ashell["rb_plus"]["R"], gamma=ashell["gamma_plus"]["R"])},
               R=R, seeds=dict(mock_sky="20261203000 + k (cs1_mocks)", companions=f"{H4_SEED0} + k", fits=f"{H4_SEED0 + 5000} + 10 k"),
               tables=CF.rel(TABLES250), tables_sha256=CF.sha256(TABLES250), calib_file=CF.rel(CALIB), calib_sha256=CF.sha256(CALIB),
               code_sha256=dep_hashes(),
               shell_note="the shell rows use the 250 pc field tables (distance bin clipped) and one draw of the planning population; "
                          "S7 recomputes H4 on the real shell catalogue's own pairs with the shell's own field tables (--catalog mode)")
    json.dump(out, open(os.path.join(HERE, "cs1_h4.json"), "w"), indent=1, default=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("--run250", action="store_true")
    ap.add_argument("--runshell", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--R", type=int, default=32)
    ap.add_argument("--nproc", type=int, default=3)
    ap.add_argument("--catalog"); ap.add_argument("--stage-a"); ap.add_argument("--corr"); ap.add_argument("--tables"); ap.add_argument("--out")
    ap.add_argument("--colour-from-stage-a", action="store_true")
    a = ap.parse_args()
    if a.calibrate or a.all:
        calibrate()
    if a.all or (a.run250 and a.runshell):
        a250, val = run250(a.R, a.nproc)
        ash = runshell(a.R, a.nproc)
        write_predictions(a250, ash, val, a.R)
    elif a.run250:
        run250(a.R, a.nproc)
    elif a.runshell:
        runshell(a.R, a.nproc)
    if a.catalog:
        # S7 mode: the real shell catalogue's non-velocity columns, its stars' errors, the shell's own field tables
        OUT = []; P = P_(OUT)
        calib = json.load(open(CALIB))
        mod = Model(a.tables, calib)
        c = M.read_cols(a.catalog, M.NONVEL_COLS)
        star = M.load_star_errors(a.stage_a, a.corr, c["source_id1"], c["source_id2"])
        B = CF.load_base(a.stage_a, cols=("source_id", "phot_g_mean_mag", "bp_rp"))
        sid = B["source_id"]; o = np.argsort(sid); sp = {}
        for t, x in (("1", c["source_id1"]), ("2", c["source_id2"])):
            kk = o[np.searchsorted(sid[o], x)]
            sp["G" + t] = B["phot_g_mean_mag"][kk].astype(float); sp["col" + t] = B["bp_rp"][kk].astype(float)
        agg, _ = run_pairs(c, star, sp, mod, a.R, a.nproc, p_veto_250(), "catalog", P)
        print_agg(agg, "catalog", P)
        vword = json.load(open(os.path.join(HERE, "cs1_h4_validation.json")))["word"]
        json.dump(dict(H4=scorer_block(agg, vword == "PASS"), H4_detail={sn: dict(rb=agg["rb"][sn], gamma=agg["gamma"][sn]) for sn in ("R", "C1", "C2")},
                       R=a.R, validation_word=vword, code_sha256=dep_hashes(),
                       tables_sha256=CF.sha256(a.tables), calib_sha256=CF.sha256(CALIB), catalogue_sha256=CF.sha256(a.catalog)),
                  open(a.out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
