#!/usr/bin/env python3
"""famE / e4_wb_gamma.py -- G2: the wide-binary gamma_v of each family-E member through the frozen estimator, with the
estimator first validated on Arm A itself; plus the post hoc DR4 bin shape (r_b, ARA5's catalogue-pair route).

Estimator (validated mapping): Amendment 10's PART D (prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py, lines 579-752)
mirrored here: its make_population_oriented / gamma_full_solve / run_fit_case / one_seed are COPIED (the file runs at module
level and cannot be imported without re-running everything); the frozen pipeline wide_binary_pipeline.py is imported
read-only (model_medians, bin_medians, fit_gamma, gamma_of_y, y_extN, make_population). The two-body benchmark F_TM is
recomputed with PART C2's exact_two_body, copied verbatim. The boost tables B_r(y, theta) come from THIS lane's 2-D solver
(e3_q2_2d.py; Arm A when the screen is off), not from the full-solve's own solver.
  V1  Arm A, unscreened, base seeds 4242 / 4243: total-mass (floor) and benchmark-corrected (top) reproduce 1.1614 / 1.1814
      (canonical) and 1.1917 / 1.2267 (alt) within +-0.01. If not, G2 is NOT EVALUATED.
Members: the boost of a pair at separation r with the companion's anomaly carried through the member's screen:
  - E1c (Galileon) and E2 (k-mouflage), (*)-form: B_r from the 2-D solve with the member's screen around the source star
    (the test star's own screen passes a uniform field exactly for E1c, times T1_self for E2 (0.60 for m = 1)).
  - E3 (*)-form (no action): the test star sits at the centre of its own screen; the companion's anomaly reaches it times the
    l = 1 transfer at the stellar surface T1_self(R_star / r_s) (1e-3 .. 1e-14): B_rel = 1 + (B - 1) T1_self.
  - E3 variational (key field dynamical): the force reaches the star through the key (e2: T1 physical -> 1), B_rel = B_r
    of Arm A at separations >> r_s (that member already fails G1).
G2 word: PASSES iff the member's [total-mass, corrected] interval overlaps the registered band on both footings, and the
midpoint rule (midpoint inside the band) is printed beside. POST HOC beside the gates: r_b in ARA5's seven bins on the DR4
catalogue pairs (ARA5's cat_geometry / orbits3 / rb_pred / chi2s copied verbatim from closure_2026_12_03/ARA5_dr4_shape_test/
ara5.py; the catalogue is read, not written), labelled POST HOC, information only.
kappa = 1/2 FITTED. Footings never pooled. The DR4 wide-binary fit is never used as a gate here.

Usage: python3 e4_wb_gamma.py [--twin]   (twin: B_r tables built with the wrong angle origin theta -> pi - theta; V1 must fail)
"""
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import e3_q2_2d as Q  # noqa: E402
import e_screens as S  # noqa: E402

sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only; main() is __main__-guarded)
sys.path.pop(0)

TWIN = "--twin" in sys.argv
CHECKS = []
OUT = {"twin": TWIN}
A0P = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
REGISTERED_A9 = {"canonical": 1.2139, "alt": 1.2592}
AU = 1.495978707e11
R_SUN_AU = 0.00465


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}", flush=True)


def nu(y):
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(y, 1e-300))
    return 1.0 / (1.0 - np.exp(-s))


def dnu_dy(y):
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(y, 1e-300))
    u = 1.0 - np.exp(-s)
    du = np.exp(-s) / (2.0 * s)
    return -du / u ** 2


# ---------------------------------------------------------------- PART C2 benchmark, copied verbatim (exact_two_body)
def exact_two_body(y_tot, q, nrho=480, nz=960):
    Mt = 1.0
    M1, M2 = Mt / (1 + q), q * Mt / (1 + q)
    r0 = np.sqrt(Mt / y_tot)
    z1, z2 = -r0 / 2, r0 / 2
    rmax = 3.0e3 * max(r0, 1.0)
    rho = np.logspace(np.log10(1e-3 * r0), np.log10(rmax), nrho)
    zp = np.logspace(np.log10(1e-3 * r0), np.log10(rmax), nz // 2)
    z = np.concatenate([-zp[::-1], zp])
    RHO, Z = np.meshgrid(rho, z, indexing="ij")
    d1r, d1z = RHO, Z - z1
    d2r, d2z = RHO, Z - z2
    s1 = np.sqrt(d1r ** 2 + d1z ** 2)
    s2 = np.sqrt(d2r ** 2 + d2z ** 2)
    gr = -(M1 * d1r / s1 ** 3 + M2 * d2r / s2 ** 3)
    gz = -(M1 * d1z / s1 ** 3 + M2 * d2z / s2 ** 3)
    gm = np.hypot(gr, gz)
    Jrr = -(M1 * (1 / s1 ** 3 - 3 * d1r ** 2 / s1 ** 5) + M2 * (1 / s2 ** 3 - 3 * d2r ** 2 / s2 ** 5))
    Jzz = -(M1 * (1 / s1 ** 3 - 3 * d1z ** 2 / s1 ** 5) + M2 * (1 / s2 ** 3 - 3 * d2z ** 2 / s2 ** 5))
    Jrz = -(M1 * (-3 * d1r * d1z / s1 ** 5) + M2 * (-3 * d2r * d2z / s2 ** 5))
    dgm_r = (gr * Jrr + gz * Jrz) / np.maximum(gm, 1e-300)
    dgm_z = (gr * Jrz + gz * Jzz) / np.maximum(gm, 1e-300)
    Sx = -dnu_dy(gm) * (dgm_r * gr + dgm_z * gz)

    def a_ph_z(zstar):
        dz = zstar - Z
        ker = dz * RHO / np.maximum(RHO ** 2 + dz ** 2, 1e-300) ** 1.5
        return -0.5 * np.trapz(np.trapz(Sx * ker, rho, axis=0), z)

    a_rel = Mt / r0 ** 2 + (a_ph_z(z1) - a_ph_z(z2))
    eps_ex = a_rel / (Mt / r0 ** 2) - 1.0
    y1_, y2_ = M1 / r0 ** 2, M2 / r0 ** 2
    eps_ps = (nu(y2_) * M2 + nu(y1_) * M1) / Mt - 1.0
    eps_tm = float(nu(y_tot)) - 1.0
    return eps_ex, eps_ps, eps_tm


Y_BENCH = np.array([3.162, 5.62, 10.0, 17.8, 31.6])
LY_BENCH = np.log10(Y_BENCH)


def f_tm_table():
    rows = []
    for yv in Y_BENCH:
        row = []
        for q in (0.3, 0.5, 0.7, 1.0):
            e_ex, _, e_tm = exact_two_body(yv, q)
            row.append(e_tm / e_ex)
        rows.append(np.median(row))
    return np.maximum(np.array(rows), 1.0)


# ---------------------------------------------------------------- boost tables from this lane's 2-D solver
def boost_table(foot, Zf=None, rs=1.0):
    a0 = A0P[foot]
    eta = wbp.GEXT_PHYS / a0
    Gd = Q.Grid(rin=2e-4, rout=1000.0, ns=400, nt=64, lmax=20)
    with np.errstate(all="ignore"):
        phi, it, du, yNe = Q.solve(Gd, Q.mu_of_x, eta, Zf=Zf, rs=rs)
    dphi_dr = np.gradient(phi, Gd.s, axis=0) / Gd.r[:, None]
    r, c = Gd.r[:, None], Gd.c[None, :]
    Br = r ** 2 * (1.0 / r ** 2 + (eta - yNe) * c + dphi_dr)
    th = Gd.t.copy()                          # ascending theta, measured from the external field direction
    if TWIN:
        Br = Br[:, ::-1]
    ly = np.log10(1.0 / Gd.r ** 2)[::-1]      # ascending log y
    return {"ly": ly, "th": th, "Br": Br[::-1], "iterations": it, "change": du}


def make_interp(tab):
    ly, th, Brr = tab["ly"], tab["th"], tab["Br"]

    def interp(ly_q, th_q):
        ly_q = np.clip(ly_q, ly[0], ly[-1])
        th_q = np.clip(th_q, th[0], th[-1])
        i = np.clip(np.searchsorted(ly, ly_q) - 1, 0, len(ly) - 2)
        j = np.clip(np.searchsorted(th, th_q) - 1, 0, len(th) - 2)
        fy = (ly_q - ly[i]) / (ly[i + 1] - ly[i])
        ft = (th_q - th[j]) / (th[j + 1] - th[j])
        return ((1 - fy) * (1 - ft) * Brr[i, j] + fy * (1 - ft) * Brr[i + 1, j]
                + (1 - fy) * ft * Brr[i, j + 1] + fy * ft * Brr[i + 1, j + 1])
    return interp


# ---------------------------------------------------------------- PART D mirror (copied from the full-solve file)
def make_population_oriented(N, rng, a0):
    dr4 = True
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25. ** 3, 250. ** 3, N)) ** (1 / 3.)
    p = -0.6
    lo, hi = (2 * 0.5) ** p, (30 * 2.0) ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * wbp.KAU
    e = np.sqrt(rng.uniform(0, 1, N))
    Ma = rng.uniform(0, 2 * np.pi, N)
    E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n_ = np.sqrt(wbp.G * Mt * wbp.MSUN / a_sma ** 3)
    b_ = a_sma * np.sqrt(1 - e ** 2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n_ / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N)
    si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    r3d = np.linalg.norm(r3, axis=0)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = wbp.G * Mt * wbp.MSUN / r3d ** 2
    eh = rng.standard_normal((3, N))
    eh /= np.linalg.norm(eh, axis=0)
    psi = np.arccos(np.clip(np.sum(r3 * eh, axis=0) / r3d, -1, 1))
    sp_norm = np.hypot(r3[0], r3[1])
    ep_norm = np.hypot(eh[0], eh[1])
    cosphi_proj = np.abs(r3[0] * eh[0] + r3[1] * eh[1]) / np.maximum(sp_norm * ep_norm, 1e-30)
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.)
    G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, dr4) ** 2 + wbp.sigma_pm(G2, dr4) ** 2)
    splx = 1 / np.sqrt(wbp.sigma_plx(G1, dr4) ** -2 + wbp.sigma_plx(G2, dr4) ** -2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > 2 * wbp.KAU) & (s_obs < 30 * wbp.KAU) & (d < 250.)
           & (np.maximum(G1, G2) < 17.) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel],
                d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel],
                g_true=g_true[sel], psi=psi[sel], cosphi_proj=cosphi_proj[sel],
                M1=M1[sel], M2=M2[sel], Mt=Mt[sel], r3d=r3d[sel],
                g_proj=wbp.G * M_obs[sel] * wbp.MSUN / s_obs[sel] ** 2,
                vc_obs=np.sqrt(wbp.G * M_obs[sel] * wbp.MSUN / s_obs[sel] ** 2 * s_obs[sel]))


def vtilde_injected(pop, gamma_sys):
    vX = (gamma_sys * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vY = (gamma_sys * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


def gamma_composed(pop, itp, a0, composition, F_TM, selfT=None):
    y1 = wbp.G * pop['M1'] * wbp.MSUN / pop['r3d'] ** 2 / a0
    y2 = wbp.G * pop['M2'] * wbp.MSUN / pop['r3d'] ** 2 / a0
    yt = np.maximum(y1 + y2, 1e-12)
    B_rel = itp(np.log10(yt), pop['psi'])
    if composition == "corrected":
        fcorr = np.where(yt >= Y_BENCH[0], np.interp(np.log10(yt), LY_BENCH, F_TM), 1.0)
        B_rel = 1.0 + (B_rel - 1.0) / fcorr
    if selfT is not None:
        B_rel = 1.0 + (B_rel - 1.0) * selfT(pop)
    return np.sqrt(np.maximum(B_rel, 0.0))


def run_fit_case(pop_data, gamma_sys, mod, a0, rng):
    vt = vtilde_injected(pop_data, gamma_sys)
    logy = np.log10(pop_data['g_proj'] / a0)
    med_d, sig_d, _ = wbp.bin_medians(logy, vt, boot=200, rng=rng)
    g, sg, chi2, nb, kap = wbp.fit_gamma(med_d, sig_d, mod, wbp.GRID)
    return g, sg, kap


def one_seed(foot, seed, cases, F_TM):
    """cases: {name: (interp, selfT or None)}; returns debiased total-mass and corrected gamma for each case."""
    a0 = A0P[foot]
    rng = np.random.default_rng(seed)
    pop_d = make_population_oriented(140000, rng, a0)
    keep = rng.permutation(len(pop_d['pmx']))[:30000]
    pop_d = {k: v[keep] for k, v in pop_d.items()}
    pop_m = wbp.make_population(400000, rng, dr4=True)
    mod = wbp.model_medians(pop_m, a0, wbp.GRID, rng)
    tgt = REGISTERED_A9[foot]
    g_iso = wbp.gamma_of_y(pop_d['g_true'] / a0, tgt, wbp.y_extN(a0))
    gC1, _, _ = run_fit_case(pop_d, g_iso, mod, a0, rng)
    bias = gC1 - tgt
    res = {"bias": bias}
    # mirror the full-solve's base-seed call order for Arm A (C2 iso-shape control, then per-star) so the rng state matches
    itpA, _ = cases["Arm A"]
    tabA = cases["_tabA"]
    w = np.sin(tabA["th"]) * np.gradient(tabA["th"])
    B_avg_r = (tabA["Br"] * w[None, :]).sum(1) / w.sum()
    y_t = pop_d['g_true'] / a0
    B_avg = np.interp(np.log10(np.clip(y_t, 1e-9, 1e9)), tabA["ly"], B_avg_r)
    gC2, _, _ = run_fit_case(pop_d, np.sqrt(np.maximum(B_avg, 0.0)), mod, a0, rng)
    res["iso_shape"] = gC2 - bias
    y1 = wbp.G * pop_d['M1'] * wbp.MSUN / pop_d['r3d'] ** 2 / a0
    y2 = wbp.G * pop_d['M2'] * wbp.MSUN / pop_d['r3d'] ** 2 / a0
    Bps = (itpA(np.log10(y2), pop_d['psi']) * pop_d['M2'] + itpA(np.log10(np.maximum(y1, 1e-12)), np.pi - pop_d['psi']) * pop_d['M1']) / pop_d['Mt']
    gps, _, _ = run_fit_case(pop_d, np.sqrt(np.maximum(Bps, 0.0)), mod, a0, rng)
    res["perstar"] = gps - bias
    for name, val in cases.items():
        if name.startswith("_"):
            continue
        itp, selfT = val
        for comp in ("totalmass", "corrected"):
            g_, s_, k_ = run_fit_case(pop_d, gamma_composed(pop_d, itp, a0, comp, F_TM, selfT), mod, a0, rng)
            res[(name, comp)] = (g_ - bias, s_, k_)
    return res


# ---------------------------------------------------------------- ARA5 post hoc machinery (copied verbatim)
EDGES = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
RB_MEAS = np.array([0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035])
RB_SIG = np.array([0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839])
KORB = 40
CAT4 = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")


def orbits3(rng, alpha, m):
    e = rng.uniform(0, 1, m) ** (1 / (alpha + 1)); Mn = rng.uniform(0, 2 * math.pi, m); E = Mn.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    r = 1 - e * np.cos(E); x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E); vx = -np.sin(E) / r; vy = np.sqrt(1 - e * e) * np.cos(E) / r
    ci = rng.uniform(-1, 1, m); w = rng.uniform(0, 2 * math.pi, m)
    X = x * np.cos(w) - y * np.sin(w); Y = x * np.sin(w) + y * np.cos(w); VX = vx * np.cos(w) - vy * np.sin(w); VY = vx * np.sin(w) + vy * np.cos(w)
    rs = np.hypot(X, Y * ci); vs = np.hypot(VX, VY * ci); si = np.sqrt(1 - ci * ci)
    return rs, vs * np.sqrt(rs), r / rs, X / r, Y * ci / r, Y * si / r


def cat_geometry(path, G_, MS_, AU_):
    d = np.genfromtxt(path, delimiter=",", names=True)
    s = d["sep_kAU"] * 1e3 * AU_; M1 = d["M1_msun"]; M2 = d["M2_msun"]; Mt = (M1 + M2) * MS_; n = len(s)
    lg, bg = np.radians(d["l_gal"]), np.radians(d["b_gal"]); GL, GB, GN = -np.sin(lg), -np.sin(bg) * np.cos(lg), np.cos(bg) * np.cos(lg)
    rng = np.random.default_rng(2026110302); idx = np.repeat(np.arange(n), KORB); _, vN, ratio, ux, uy, uz = orbits3(rng, 1.2, n * KORB)
    om = np.random.default_rng(2026110402).uniform(0, 2 * math.pi, n * KORB)
    mu = (np.cos(om) * ux - np.sin(om) * uy) * GL[idx] + (np.sin(om) * ux + np.cos(om) * uy) * GB[idx] + uz * GN[idx]
    vt_obs = d["v_perp_kms"] * 1e3 / np.sqrt(G_ * Mt / s)
    return dict(n=n, idx=idx, s=s, s_kAU=d["sep_kAU"], sk_rep=d["sep_kAU"][idx], vN=vN, r3=s[idx] * ratio, mu=mu, Mt=Mt[idx],
                M1=M1[idx] * MS_, M2=M2[idx] * MS_, Mt_pair=Mt, vt_obs=vt_obs)


def rb_pred(geo, vb, nboot=20):
    v0 = geo["vN"]; v1 = v0 * vb; sk = geo["sk_rep"]; out, sig = [], []
    masks = [(sk >= lo) & (sk < hi) for lo, hi in zip(EDGES[:-1], EDGES[1:])]
    for m in masks:
        out.append(np.median(v1[m & (v1 < wbp.VTCAP)]) / np.median(v0[m & (v0 < wbp.VTCAP)]) - 1)
    rr = np.random.default_rng(7); n = geo["n"]; bs = []
    for _ in range(nboot):
        pk = rr.integers(0, n, n); ii = (pk[:, None] * KORB + np.arange(KORB)[None, :]).ravel()
        a0_, a1_, sb = v0[ii], v1[ii], sk[ii]; row = []
        for lo, hi in zip(EDGES[:-1], EDGES[1:]):
            m = (sb >= lo) & (sb < hi); row.append(np.median(a1_[m & (a1_ < wbp.VTCAP)]) / np.median(a0_[m & (a0_ < wbp.VTCAP)]) - 1)
        bs.append(row)
    return np.array(out), np.array(bs).std(0, ddof=1)


def chi2s(rp, sp, meas=RB_MEAS):
    from scipy.stats import chi2 as CHI2
    s2 = RB_SIG ** 2 + sp ** 2; c0 = float(np.sum((meas - rp) ** 2 / s2))
    ym, yp = 1 + meas, 1 + rp; c = float(np.sum(ym * yp / s2) / np.sum(yp * yp / s2)); c = max(c, 1.0)
    cc = float(np.sum((ym - c * yp) ** 2 / s2))
    return dict(chi2_0=c0, p_0=float(CHI2.sf(c0, 7)), c=c, chi2_c=cc, p_c=float(CHI2.sf(cc, 6)))


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    print("e4_wb_gamma.py -- G2 through the frozen estimator; post hoc DR4 bin shape beside" + (" [TWIN]" if TWIN else ""))
    print(f"  pipeline sha256 {hashlib.sha256(open(os.path.join(REPO, 'prep_2026/gaia_dr4_prep/wide_binary_pipeline.py'), 'rb').read()).hexdigest()[:16]} (read-only)")
    F_TM = f_tm_table()
    print(f"  two-body benchmark f_tm(y) at y = {', '.join(f'{v:.1f}' for v in Y_BENCH)}: {', '.join(f'{v:.3f}' for v in F_TM)}"
          f"  ({time.time()-t0:.0f} s)", flush=True)
    OUT["F_TM"] = F_TM.tolist()
    # tables
    tabs = {}
    rM_AU = {f: math.sqrt(wbp.G * wbp.MSUN / a0) / AU for f, a0 in A0P.items()}
    member_specs = {
        "E1c Galileon rV=300AU": (S.Z_galileon, 300.0, None),
        "E1c Galileon rV=1000AU": (S.Z_galileon, 1000.0, None),
        "E2 k-mouflage m=1 rK=100AU": (lambda x: S.Z_kmouflage(x, 1.0), 100.0, "kmouf1"),
        "E3 (*)-form n=3/2 rs=300AU": (lambda x: S.Z_isotropic(x, 1.5), 300.0, "e3self"),
        "E3 (*)-form n=2 rs=100AU": (lambda x: S.Z_isotropic(x, 2.0), 100.0, "e3self"),
    }
    for foot in A0P:
        tabs[(foot, "Arm A")] = boost_table(foot)
        for name, (Zf, rs_AU, _) in member_specs.items():
            tabs[(foot, name)] = boost_table(foot, Zf, rs_AU / rM_AU[foot])
    print(f"  boost tables built ({time.time()-t0:.0f} s)", flush=True)

    # self-transfer functions (the test star's own screen) at the stellar surface, R ~ M^0.8 R_sun, r_s ~ M^(1/2)
    def selfT_factory(kind, Zf, rs_AU):
        if kind is None:
            return None
        def f(pop):
            Mt = pop['M2']
            Rst = R_SUN_AU * Mt ** 0.8
            rs = rs_AU * np.sqrt(Mt)
            xs = np.geomspace(1e-9, 10, 400)
            tf, _, _, _ = S.transfer(Zf, 1, xs)
            return np.interp(np.log(Rst / rs), np.log(xs), tf)
        return f

    results = {}
    for foot in A0P:
        cases = {"Arm A": (make_interp(tabs[(foot, "Arm A")]), None), "_tabA": tabs[(foot, "Arm A")]}
        for name, (Zf, rs_AU, kind) in member_specs.items():
            cases[name] = (make_interp(tabs[(foot, name)]), selfT_factory(kind, Zf, rs_AU))
        seed = 4242 + (0 if foot == "canonical" else 1)
        res = one_seed(foot, seed, cases, F_TM)
        results[foot] = res
        print(f"\n  [{foot}] base seed {seed}: estimator bias {res['bias']:+.4f}")
        print(f"    diagnostics: iso-shape control {res['iso_shape']:.4f}, per-star (Arm A) {res['perstar']:.4f}")
        for name in [k for k in cases if not k.startswith("_")]:
            gt, gc = res[(name, "totalmass")][0], res[(name, "corrected")][0]
            lo, hi = BAND[foot]
            overlap = (gc >= lo) and (gt <= hi) if gc >= gt else (gt >= lo and gc <= hi)
            mid = 0.5 * (gt + gc)
            print(f"    {name:30s} total-mass {gt:.4f}  corrected {gc:.4f}  midpoint {mid:.4f}  "
                  f"band [{lo}, {hi}]: overlap {'YES' if overlap else 'NO'}, midpoint {'inside' if lo <= mid <= hi else 'outside'}",
                  flush=True)
    va = results
    ok_v = (abs(va["canonical"][("Arm A", "totalmass")][0] - 1.1614) < 0.01 and abs(va["canonical"][("Arm A", "corrected")][0] - 1.1814) < 0.01
            and abs(va["alt"][("Arm A", "totalmass")][0] - 1.1917) < 0.01 and abs(va["alt"][("Arm A", "corrected")][0] - 1.2267) < 0.01)
    check("V1 estimator validated: Arm A unscreened through this lane's tables reproduces the registered band anchors within +-0.01",
          ok_v, f"canonical {va['canonical'][('Arm A','totalmass')][0]:.4f} / {va['canonical'][('Arm A','corrected')][0]:.4f}, "
          f"alt {va['alt'][('Arm A','totalmass')][0]:.4f} / {va['alt'][('Arm A','corrected')][0]:.4f}")
    OUT["gamma"] = {f: {f"{k[0]}|{k[1]}": v for k, v in r_.items() if isinstance(k, tuple)} for f, r_ in results.items()}
    OUT["V1_pass"] = ok_v
    words = {}
    for name in ["Arm A"] + list(member_specs):
        wds = []
        for foot in A0P:
            gt, gc = results[foot][(name, "totalmass")][0], results[foot][(name, "corrected")][0]
            lo, hi = BAND[foot]
            wds.append((gc >= lo and gt <= hi))
        words[name] = ("PASSES" if all(wds) else "FAILS") if ok_v else "NOT EVALUATED"
    OUT["G2_words"] = words
    print("\n  G2 words (overlap rule, both footings): " + "; ".join(f"{k}: {v}" for k, v in words.items()))

    # ------------------------------------------------------------ POST HOC: r_b on the DR4 catalogue pairs (information only)
    print("\n  POST HOC (information only; statistical errors only; no registered weight): r_b in ARA5's seven bins")
    geo = cat_geometry(CAT4, wbp.G, wbp.MSUN, AU)
    print(f"  catalogue {os.path.relpath(CAT4, REPO)} sha256 {hashlib.sha256(open(CAT4, 'rb').read()).hexdigest()[:16]} ({geo['n']} pairs)")
    OUT["posthoc_rb"] = {}
    for foot, a0 in A0P.items():
        for name in ["Arm A"] + list(member_specs):
            itp = make_interp(tabs[(foot, name)])
            yt = wbp.G * geo["Mt"] / geo["r3"] ** 2 / a0
            B = itp(np.log10(np.maximum(yt, 1e-12)), np.arccos(np.clip(geo["mu"], -1, 1)))
            kind = member_specs.get(name, (None, None, None))[2]
            if kind is not None:
                Zf, rs_AU, _ = member_specs[name]
                xs = np.geomspace(1e-9, 10, 400)
                tf, _, _, _ = S.transfer(Zf, 1, xs)
                Rst = R_SUN_AU * (geo["M2"] / wbp.MSUN) ** 0.8
                rs = rs_AU * np.sqrt(geo["M2"] / wbp.MSUN)
                B = 1 + (B - 1) * np.interp(np.log(Rst / rs), np.log(xs), tf)
            vb = np.sqrt(np.maximum(B, 0))
            rp, sp_ = rb_pred(geo, vb)
            cs = chi2s(rp, sp_)
            OUT["posthoc_rb"][f"{foot}|{name}"] = {"rb": rp.tolist(), "rb_sig": sp_.tolist(), **cs}
            print(f"    [{foot:9s}] {name:30s} r_b " + " ".join(f"{v:+.3f}" for v in rp)
                  + f"   chi2_0 {cs['chi2_0']:6.1f} (p {cs['p_0']:.1e}), c {cs['c']:.3f}, chi2_c {cs['chi2_c']:6.1f}", flush=True)
    print("    measured r_b " + " ".join(f"{v:+.3f}" for v in RB_MEAS))
    nf = sum(1 for _, ok, _ in CHECKS if not ok)
    OUT["checks"] = [{"label": l_, "pass": o_, "detail": d_} for l_, o_, d_ in CHECKS]
    OUT["runtime_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(HERE, "e4_wb_gamma_TWIN.json" if TWIN else "e4_wb_gamma.json"), "w"), indent=1, default=float)
    print(f"\ne4_wb_gamma: {len(CHECKS)-nf}/{len(CHECKS)} checks pass; runtime {time.time()-t0:.0f} s")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
