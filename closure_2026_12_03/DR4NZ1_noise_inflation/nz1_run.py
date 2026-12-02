#!/usr/bin/env python3
"""DR4NZ1: Gaia measurement-noise bias of the registered DR4 wide-binary statistics (criteria FROZEN_CRITERIA.md, 9f3058983f).

Newtonian mock skies on the registered catalogue's own 7,416 pairs (the pipeline's orbit conventions, conditioned on each pair's
projected separation), per-pair Gaia noise from each star's own 3x3 covariance, observables computed as the builder computes them,
then DP8's registered r_b and the frozen pipeline's gamma_inf fit.  Read-only on every input; writes only nz1_results.json / .out
here and scratch files under real_research/data/widebinaries/dr4_extract_bulk/nz1/.
POST HOC, information only; statistical errors only; no registered label changes; this measures a property of the estimator,
not of gravity.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
  python3 -B nz1_run.py [--R 64] [--nproc 4]
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, socket, time
import multiprocessing as mp
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4NZ1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/nz1")
CAT = os.path.join(REL, "wide_binaries_dr4.csv")
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only)
import importlib.util  # noqa: E402
_spec = importlib.util.spec_from_file_location("dp8_ro", os.path.join(ROOT, "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"))
dp8 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(dp8)

G, MSUN, AU, KAU = wbp.G, wbp.MSUN, wbp.AU, wbp.KAU
FOOT = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
REG_GAMMA = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
REG_NEWTON = {"canonical": 0.9919, "alt": 0.9794}
REG_RB = [0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035]
MSPLIT = 1.2535
SEED0 = 20261203
NPOOL = 4_000_000
VARIANTS = {  # name: (pm inflation, parallax inflation, velocity boost, mass scatter)
    "N0": (0.0, 0.0, 1.0, False), "f1.0": (1.0, 1.0, 1.0, False), "f1.1": (1.1, 1.0, 1.0, False), "f1.3": (1.3, 1.0, 1.0, False),
    "f1.5": (1.5, 1.0, 1.0, False), "f2": (2.0, 1.0, 1.0, False), "f3": (3.0, 1.0, 1.0, False), "f5": (5.0, 1.0, 1.0, False),
    "T2": (2.0, 2.0, 1.0, False), "T3": (1.0, 1.0, 1.05, False), "T3N0": (0.0, 0.0, 1.05, False), "MV": (1.0, 1.0, 1.0, True),
    # POST-RESULT ADDITION (departure D3, information only): the perspective terms, not measurement noise; 5th entry = True
    "PERSP": (1.0, 1.0, 1.0, False, True), "PERSP_N0": (0.0, 0.0, 1.0, False, True)}
GAMMA_SPLIT_VARIANTS = ("N0", "f1.0")


# ---------------------------------------------------------------- copied orbit lines (make_population, verbatim maths)
def make_population_truth(N, rng, dr4=True, dmax_pc=250., smin_kAU=2., smax_kAU=30., Gcut=17., ecc='thermal'):
    """wbp.make_population with the same rng calls in the same order, also returning the noiseless truth (identity checked)."""
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25. ** 3, dmax_pc ** 3, N)) ** (1 / 3.)
    p = -0.6
    lo, hi = (smin_kAU * 0.5) ** p, (smax_kAU * 2.0) ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * KAU
    e = np.sqrt(rng.uniform(0, 1, N)) if ecc == 'thermal' else rng.uniform(0, 1, N)
    Ma = rng.uniform(0, 2 * np.pi, N); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n = np.sqrt(G * Mt * MSUN / a_sma ** 3)
    b_ = a_sma * np.sqrt(1 - e ** 2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    s_proj = np.hypot(r3[0], r3[1])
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
    sel = ((s_obs > smin_kAU * KAU) & (s_obs < smax_kAU * KAU) & (d < dmax_pc)
           & (np.maximum(G1, G2) < Gcut) & (d_obs > 0) & (M_obs > 0.2))
    vt_true = np.hypot(v3[0], v3[1]) / np.sqrt(G * Mt * MSUN / s_proj)
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel], d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel],
                vc_obs=np.sqrt(G * M_obs[sel] * MSUN / s_obs[sel]), s_true=s_proj[sel], vt_true=vt_true[sel])


def orbit_pool(n, rng):
    """unit-a, unit-GM orbits with the pipeline's e / phase / orientation conventions; u = s_proj / a, vtilde vector, angle of r."""
    e = np.sqrt(rng.uniform(0, 1, n))
    Ma = rng.uniform(0, 2 * np.pi, n); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    b_ = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(E) - e, b_ * np.sin(E)
    Ed = 1 / (1 - e * np.cos(E))
    vxo, vyo = -np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    u = np.hypot(r3[0], r3[1])
    o = np.argsort(u)
    u = u[o]
    vx, vy = v3[0][o] * np.sqrt(u), v3[1][o] * np.sqrt(u)       # vtilde components: v / sqrt(GM/s_proj) = v sqrt(u) at a = GM = 1
    phi = np.arctan2(r3[1], r3[0])[o]
    zl = r3[2][o]                                                # line-of-sight offset of star 2 from star 1, units of a
    W = np.concatenate([[0.0], np.cumsum(u ** 0.6)])
    return dict(u=u, vx=vx, vy=vy, phi=phi, zl=zl, W=W)


def draw_orbits(pool, s_kAU, rng):
    """indices into the pool, conditioned on s_proj = s (a^-1.6 on [1, 60] kAU -> weight u^0.6 on u in [s/60, s/1])."""
    u, W = pool["u"], pool["W"]
    i0 = np.searchsorted(u, s_kAU / 60.0, "left")
    i1 = np.searchsorted(u, s_kAU / 1.0, "right")
    x = W[i0] + rng.random(len(s_kAU)) * (W[i1] - W[i0])
    j = np.searchsorted(W, x, "right") - 1
    return np.clip(j, i0, i1 - 1)


# ---------------------------------------------------------------- inputs
def load_inputs():
    rows = list(csv.DictReader(open(CAT)))
    c = {k: np.array([float(r[k]) for r in rows]) for k in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "pa_deg")}
    c["sid1"] = np.array([int(r["source_id1"]) for r in rows]); c["sid2"] = np.array([int(r["source_id2"]) for r in rows])
    S = np.load(os.path.join(EXT, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    def rows_of(x):
        k = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[k] == x)
        return k
    k1, k2 = rows_of(c["sid1"]), rows_of(c["sid2"])
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz"))
    cs = cz["source_id"]; co = np.argsort(cs)
    def crow(x):
        k = co[np.searchsorted(cs[co], x)]
        assert np.all(cs[k] == x), "correlation missing"
        return k
    j1, j2 = crow(c["sid1"]), crow(c["sid2"])
    star = {}
    for t, k, j in (("1", k1, j1), ("2", k2, j2)):
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec", "radial_velocity"):
            star[f + t] = np.asarray(S[f][k], float)
        star["r_pa" + t] = np.asarray(cz["parallax_pmra_corr"][j], float)
        star["r_pd" + t] = np.asarray(cz["parallax_pmdec_corr"][j], float)
    return c, star


def chol(star, t):
    e = np.vstack([star["parallax_error" + t], star["pmra_error" + t], star["pmdec_error" + t]]).T
    C = np.zeros((len(e), 3, 3))
    C[:, 0, 0], C[:, 1, 1], C[:, 2, 2] = e[:, 0] ** 2, e[:, 1] ** 2, e[:, 2] ** 2
    C[:, 0, 1] = C[:, 1, 0] = star["r_pa" + t] * e[:, 0] * e[:, 1]
    C[:, 0, 2] = C[:, 2, 0] = star["r_pd" + t] * e[:, 0] * e[:, 2]
    C[:, 1, 2] = C[:, 2, 1] = star["pmra_pmdec_corr" + t] * e[:, 1] * e[:, 2]
    return np.linalg.cholesky(C + 1e-18 * np.eye(3))


# ---------------------------------------------------------------- one mock sky
def mock_observables(c, star, L1, L2, oi, pool, z1, z2, zm, var):
    fpm, fplx, boost, mscat = var[:4]
    persp = len(var) > 4 and var[4]
    s, d, n = c["sep_kAU"], c["d_pc"], len(c["sep_kAU"])
    Mt_true = c["M1_msun"] * (1 + 0.055 * zm[0] if mscat else 1) + c["M2_msun"] * (1 + 0.055 * zm[1] if mscat else 1)
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3                      # km/s
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]           # orbit frame -> (E, N), r along pa
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * boost
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * boost
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)        # star 1 minus star 2 (v = 2 relative to 1)
    D = np.array([fplx, fpm, fpm])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    p = 1000.0 / d
    p1, p2 = p + n1[:, 0], p + n2[:, 0]
    if persp:
        # D3: star 1 at d - z/2, star 2 at d + z/2 (z = the orbit's line-of-sight offset, pc); a common space velocity seen at
        # two distances (mu_k = mu_sys d / d_k) and from two directions (mu1 - mu2 = + v_r theta_vec / (4.74 d)).  mu_sys =
        # star 1's measured proper motion; v_r = mean of the available RVs, 0 where none (counted in the output).
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
        mE, mN = star["pmra1"], star["pmdec1"]
        rv = GL["vr"]
        thr = (s * 1e3 / 206264.806) / d                                       # separation angle, rad
        dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
        dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d                                                            # arcsec
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))                    # ingest_csv's formula
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return sk, vt, gN


# ---------------------------------------------------------------- globals filled in the parent (shared by fork)
GL = {}


def rb_rows(sk, vt, m):
    rows = dp8.sepbins_data(sk[m], vt[m], GL["skm"], GL["vt1"])
    return np.array([r["ratio"] for r in rows]), np.array([r["sig_med"] for r in rows]), np.array([r["n"] for r in rows])


def gfit(vt, gN, m, foot, rng):
    a0 = FOOT[foot]
    med, sig, cnt = wbp.bin_medians(np.log10(gN[m] / a0), vt[m], boot=200, rng=rng)
    g, sg, chi2, nb, kap = wbp.fit_gamma(med, sig, GL["mod"][foot], wbp.GRID)
    return float(g), float(sg), float(kap)


def one_realisation(r):
    c, star, pool, subsets = GL["c"], GL["star"], GL["pool"], GL["subsets"]
    rng = np.random.default_rng(SEED0 + r)
    n = len(c["sep_kAU"])
    oi = draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    zm = rng.standard_normal((2, n))
    out = {}
    for vn, var in VARIANTS.items():
        sk, vt, gN = mock_observables(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, zm, var)
        res = {"rb": {}, "gamma": {}}
        for sn, m in subsets.items():
            res["rb"][sn] = rb_rows(sk, vt, m)[0].tolist()
        frng = np.random.default_rng(10_000 + r)
        for foot in FOOT:
            res["gamma"][foot] = {"all": gfit(vt, gN, subsets["all"], foot, frng)}
            if vn in GAMMA_SPLIT_VARIANTS:
                for sn, m in subsets.items():
                    if sn != "all":
                        res["gamma"][foot][sn] = gfit(vt, gN, m, foot, frng)
        out[vn] = res
    return out


def build_models():
    path = os.path.join(SCR, "nz1_models.npz")
    if os.path.exists(path):
        z = np.load(path)
        return {f: (z[f + "_med"], z[f + "_sig"]) for f in FOOT}
    rng = np.random.default_rng(20261216)                       # main()'s seed and first calls, in main()'s order
    pop_m = wbp.make_population(3_000_000, rng, dr4=True)
    mod_can = wbp.model_medians(pop_m, wbp.A0_CAN, wbp.GRID, rng)
    mod_alt = wbp.model_medians(pop_m, wbp.A0_ALT, wbp.GRID, rng)
    del pop_m
    np.savez(path, canonical_med=mod_can[0], canonical_sig=mod_can[1], alt_med=mod_alt[0], alt_sig=mod_alt[1])
    return {"canonical": mod_can, "alt": mod_alt}


def checks_pre(c):
    """identity of the copied population; K0 conditional sampler; DP8 model's own noise term delta_model."""
    out = {}
    pA = wbp.make_population(200_000, np.random.default_rng(777), dr4=True)
    pB = make_population_truth(200_000, np.random.default_rng(777), dr4=True)
    out["copy_identity"] = bool(all(np.array_equal(pA[k], pB[k]) for k in pA if k in pB))   # g_true / g_proj not copied
    out["copy_identity_keys"] = sorted(k for k in pA if k in pB)
    # DP8's model population with its truth
    popT = make_population_truth(dp8.NPOP, np.random.default_rng(dp8.POPSEED), dr4=True)
    _, skm, vt1 = dp8.model_population()
    skT = popT["s_obs"] / KAU
    vt1T = np.hypot(popT["pmx"] + popT["npmx"], popT["pmy"] + popT["npmy"]) * 4.74e3 * (popT["d_obs"] / 1000.) / popT["vc_obs"]
    out["dp8_population_identity"] = bool(np.array_equal(skT, skm) and np.array_equal(vt1T, vt1))
    vt_nn = popT["vt_true"]
    dm = []
    for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:]):
        mm = (skm >= lo) & (skm < hi) & (vt1 < wbp.VTCAP)
        m0 = (skm >= lo) & (skm < hi) & (vt_nn < wbp.VTCAP)
        dm.append(float(np.median(vt1[mm]) / np.median(vt_nn[m0]) - 1))
    out["delta_model"] = dm
    # K0: conditional sampler vs brute force (truth s, truth vtilde) in three windows
    pool = GL["pool"]
    rng = np.random.default_rng(4242)
    k0 = []
    sT, vT = popT["s_true"] / KAU, popT["vt_true"]
    for lo, hi in ((2, 3), (7, 10), (20, 30)):
        m = (sT >= lo) & (sT < hi)
        vb = vT[m]
        ss = np.tile(sT[m], 4)
        oi = draw_orbits(pool, ss, rng)
        vc = np.hypot(pool["vx"][oi], pool["vy"][oi])
        mb, mc = np.median(vb), np.median(vc)
        bb = [np.median(vb[rng.integers(0, len(vb), len(vb))]) for _ in range(100)]
        bc = [np.median(vc[rng.integers(0, len(vc), len(vc))]) for _ in range(100)]
        se = math.hypot(np.std(bb), np.std(bc))
        k0.append(dict(window=[lo, hi], n_brute=int(m.sum()), median_brute=float(mb), median_conditional=float(mc), z=float((mc - mb) / se)))
    out["K0"] = k0
    out["K0_PASS"] = bool(all(abs(x["z"]) <= 3 for x in k0))
    return out, skm, vt1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=64)
    ap.add_argument("--nproc", type=int, default=4)
    a = ap.parse_args()
    t0 = time.time()
    c, star = load_inputs()
    n = len(c["sep_kAU"])
    GL["c"], GL["star"] = c, star
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    GL["vr"] = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    GL["vr_frac_available"] = float(np.mean(np.isfinite(r1) | np.isfinite(r2)))
    GL["L1"], GL["L2"] = chol(star, "1"), chol(star, "2")
    GL["pool"] = orbit_pool(NPOOL, np.random.default_rng(SEED0 - 1))
    pre, skm, vt1 = checks_pre(c)
    GL["skm"], GL["vt1"] = skm, vt1
    print(f"[pre] copy identity {pre['copy_identity']}; DP8 population identity {pre['dp8_population_identity']}; "
          f"K0 {pre['K0_PASS']} {[round(x['z'], 2) for x in pre['K0']]}; delta_model {[round(x, 4) for x in pre['delta_model']]}  ({time.time() - t0:.0f} s)", flush=True)
    GL["mod"] = build_models()
    print(f"[models] built ({time.time() - t0:.0f} s)", flush=True)
    # splits
    Mt = c["M1_msun"] + c["M2_msun"]
    Gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    k2 = np.load(os.path.join(SCR, "nz1_sigma_vt.npz"))
    key = {(int(x), int(y)): v for x, y, v in zip(k2["source_id1"], k2["source_id2"], k2["sigma_vt"])}
    sig_vt = np.array([key[(int(x), int(y))] for x, y in zip(c["sid1"], c["sid2"])])
    q1, q2 = np.quantile(sig_vt, [1 / 3, 2 / 3])
    subsets = {"all": np.ones(n, bool), "mass_low": Mt < MSPLIT, "mass_high": Mt >= MSPLIT,
               "G_bright": Gf <= np.median(Gf), "G_faint": Gf > np.median(Gf),
               "sig_low": sig_vt <= np.median(sig_vt), "sig_high": sig_vt > np.median(sig_vt),
               "sig_t1": sig_vt <= q1, "sig_t2": (sig_vt > q1) & (sig_vt <= q2), "sig_t3": sig_vt > q2}
    # POST-RESULT ADDITION (departure D1, information only): the builder's sigma(vtilde) grows with the observed vtilde itself
    # (its distance and line-of-sight terms scale with vtilde), so a split on it selects on the statistic.  eta = the relative
    # proper-motion noise per component, in units of v_circ, computed from the errors, d, s and M only (no observed velocity).
    sdmu = np.sqrt(0.5 * (star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 + star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2))
    eta = 4.74047 * sdmu * c["d_pc"] / 1000 / (np.sqrt(G * Mt * MSUN / (c["sep_kAU"] * KAU)) / 1e3)
    e1, e2 = np.quantile(eta, [1 / 3, 2 / 3])
    subsets.update({"eta_t1": eta <= e1, "eta_t2": (eta > e1) & (eta <= e2), "eta_t3": eta > e2})
    from scipy.stats import spearmanr
    _, vt_cat, _ = wbp.ingest_csv(CAT)
    rho_sig_vt = float(spearmanr(sig_vt, vt_cat)[0]); rho_eta_vt = float(spearmanr(eta, vt_cat)[0])
    pm_table = dict(median_pm_err_star=float(np.median(np.concatenate([star["pmra_error1"], star["pmra_error2"], star["pmdec_error1"], star["pmdec_error2"]]))),
                    median_pipeline_sigma_pm_at_G=float(np.median(np.concatenate([wbp.sigma_pm(star["phot_g_mean_mag1"], True), wbp.sigma_pm(star["phot_g_mean_mag2"], True)]))),
                    median_ratio_actual_over_pipeline=float(np.median(np.concatenate([0.5 * (star["pmra_error1"] + star["pmdec_error1"]) / wbp.sigma_pm(star["phot_g_mean_mag1"], True),
                                                                                       0.5 * (star["pmra_error2"] + star["pmdec_error2"]) / wbp.sigma_pm(star["phot_g_mean_mag2"], True)]))),
                    median_plx_err_star=float(np.median(np.concatenate([star["parallax_error1"], star["parallax_error2"]]))),
                    median_pipeline_sigma_plx_at_G=float(np.median(np.concatenate([wbp.sigma_plx(star["phot_g_mean_mag1"], True), wbp.sigma_plx(star["phot_g_mean_mag2"], True)]))),
                    eta_median=float(np.median(eta)), eta_terciles=[float(e1), float(e2)], sig_vt_median=float(np.median(sig_vt)),
                    spearman_sig_vt_vs_vtilde=rho_sig_vt, spearman_eta_vs_vtilde=rho_eta_vt)
    print(f"[noise scale] {pm_table}", flush=True)
    GL["subsets"] = subsets
    # data side
    s_d, vt_d = dp8.read_catalogue(CAT)
    gN_d, vt_i, _ = wbp.ingest_csv(CAT)
    data = {"rb": {}, "sig": {}, "n": {}, "gamma": {f: {} for f in FOOT}}
    for sn, m in subsets.items():
        rows = dp8.sepbins_data(s_d[m], vt_d[m], skm, vt1)
        data["rb"][sn] = [r["ratio"] for r in rows]; data["sig"][sn] = [r["sig_med"] for r in rows]; data["n"][sn] = [r["n"] for r in rows]
        for f in FOOT:
            data["gamma"][f][sn] = gfit(vt_i, gN_d, m, f, np.random.default_rng(1))
    k3 = [round(x, 4) for x in data["rb"]["all"]]
    K3 = bool(all(abs(x - y) < 5e-5 for x, y in zip(k3, REG_RB)))
    print(f"[data] r_b {k3} K3 {K3}; gamma (rebuilt model) {[(f, data['gamma'][f]['all']) for f in FOOT]}  ({time.time() - t0:.0f} s)", flush=True)
    # realisations
    ctx = mp.get_context("fork")
    with ctx.Pool(a.nproc) as P:
        res = []
        for i, x in enumerate(P.imap(one_realisation, range(a.R))):
            res.append(x)
            if (i + 1) % 8 == 0:
                print(f"  realisation {i + 1}/{a.R} ({time.time() - t0:.0f} s)", flush=True)
    json.dump(dict(pre=pre, data=data, K3=K3, sig_vt_terciles=[float(q1), float(q2)], sig_vt_median=float(np.median(sig_vt)),
                   G_faint_median=float(np.median(Gf)), noise_scale=pm_table, vr_frac_available=GL["vr_frac_available"], n_subsets={k: int(v.sum()) for k, v in subsets.items()}, R=a.R, realisations=res),
              open(os.path.join(SCR, "nz1_raw.json"), "w"))
    print(f"[done] raw -> nz1_raw.json ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
