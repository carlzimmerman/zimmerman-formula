#!/usr/bin/env python3
"""DR4CS1 mock SHELL population (planning and twins), drawn before any shell data exist (criteria section 5 twins; draft 3.1).

The frozen pipeline's population model (masses, a^-1.6 separations, thermal e, isotropic orbits: wbp.make_population's draws in
its order, K0 = bit-identity with wbp.make_population in pipeline mode), with
  - true distances uniform in volume over 225-540 pc, cut 3 (250 <= d < 500) on the builder distance d = (1000/p1 + 1000/p2)/2;
  - per-star Gaia errors from the pipeline's DR4 tables x 0.92 (draft 3.1; DEPARTURES D-CS1-15), each star's own noise;
  - sky positions isotropic with |b| > 15 deg, PA = the orbit's own projected angle, the perspective terms (velocity model of
    cs1_mocks, D-CS1-03), absolute proper motions (barycentre + each star's orbital share), R_chance from the 250 pc values;
  - the builder's cuts that can be modelled: G < 17 both, parallax S/N >= 40 both, cut 5 |d1 - d2| < min(4 sigma_d, 8 pc),
    2 < s < 30 kAU (s = 1000/p1 x theta), 0.464 < M_tot < 4.31, and the vtilde-error cut sigma(vtilde) <= 0.1 max(1, vtilde/2)
    with sigma(vtilde) from the builder's vt_error_mc maths (212 trials, each star's covariance, LOS push, 5.5 % mass scatter);
  - N = 18,000 pairs per mock (a fixed random order per realisation; the first 18,000 passing pairs), paired across hypotheses.
Hypotheses as cs1_mocks (H0 f = 1.0 / 1.3, T_f, H1a, H2); a boost multiplies the true relative velocity at the true 3-D
acceleration with the footing's a0 (as vtilde_of).  Planning predictions are S4-type; S7's per-pair predictions replace them.
  python3 -B cs1_shell_popmocks.py --k0
  python3 -B cs1_shell_popmocks.py --plan [--R 64] [--nproc 4]      (writes cs1_shell_popmocks.out / .json)
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_harness as H  # noqa: E402
import cs1_mocks as M  # noqa: E402
wbp = H.wbp
G, MSUN, AU, KAU, PC = H.G, H.MSUN, H.AU, H.KAU, wbp.PC
FOOTS = M.FOOTS
D_LO, D_HI, D_IN, D_OUT = 225.0, 540.0, 250.0, 500.0
ERR_SCALE = 0.92
N_TARGET = 18000
N_DRAW = 100_000
PLAN_SEED0 = 20261203100          # planning realisations (distinct from the criteria's per-pair mock seeds)
TWIN_SEED0 = 20261203200          # twins
PLANNING_COUNT = 18202            # cs1_power.out, 250-500 R (upper bound; draft section 5)
HYPS_PLAN = ["H0_f1.0", "H0_f1.3", "T_canonical", "T_alt", "H1a_canonical", "H1a_alt", "H2_canonical", "H2_alt"]
_RCH = {}


def rchance_250():
    if not _RCH:
        _RCH["v"] = M.read_cols(H.CAT250, ("R_chance",))["R_chance"]
    return _RCH["v"]


# ---------------------------------------------------------------- truth: wbp.make_population's draws, its order
def truth(N, rng, dlo, dhi, ecc="thermal"):
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(dlo ** 3, dhi ** 3, N)) ** (1 / 3.)
    p = -0.6
    lo, hi = (2.0 * 0.5) ** p, (30.0 * 2.0) ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * KAU
    e = np.sqrt(rng.uniform(0, 1, N)) if ecc == "thermal" else rng.uniform(0, 1, N)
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
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    return dict(M1=M1, M2=M2, Mt=Mt, d=d, a=a_sma, r3=r3, v3=v3)


def pipeline_mode(N, rng, dr4=True, dmax_pc=250.):
    """truth() + wbp.make_population's own noise and selection lines: must equal wbp.make_population bit for bit (K0)."""
    T = truth(N, rng, 25., dmax_pc)
    M1, M2, Mt, d, r3, v3 = T["M1"], T["M2"], T["Mt"], T["d"], T["r3"], T["v3"]
    vv = np.sum(v3[:, :2000] ** 2, axis=0); r_ = np.linalg.norm(r3[:, :2000], axis=0)
    assert np.allclose(vv, G * Mt[:2000] * MSUN * (2 / r_ - 1 / T["a"][:2000]), rtol=1e-8)
    r3d = np.linalg.norm(r3, axis=0); s_proj = np.hypot(r3[0], r3[1]); g_true = G * Mt * MSUN / r3d ** 2
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.); G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, dr4) ** 2 + wbp.sigma_pm(G2, dr4) ** 2)
    splx = 1 / np.sqrt(wbp.sigma_plx(G1, dr4) ** -2 + wbp.sigma_plx(G2, dr4) ** -2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > 2. * KAU) & (s_obs < 30. * KAU) & (d < dmax_pc) & (np.maximum(G1, G2) < 17.) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel], d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel],
                g_true=g_true[sel], g_proj=G * M_obs[sel] * MSUN / s_obs[sel] ** 2, vc_obs=np.sqrt(G * M_obs[sel] * MSUN / s_obs[sel]))


def k0():
    a = wbp.make_population(200_000, np.random.default_rng(4711), dr4=True)
    b = pipeline_mode(200_000, np.random.default_rng(4711), dr4=True)
    ok = all(np.array_equal(a[k], b[k]) for k in a)
    print(f"K0 {'PASS' if ok else 'FAIL'}: pipeline-mode population bit-identical to wbp.make_population (seed 4711, N 200,000), keys {sorted(a)}")
    return ok


# ---------------------------------------------------------------- shell draws (truth + every random number the observation needs)
def shell_draw(N, rng):
    T = truth(N, rng, D_LO, D_HI)
    sb = np.sin(np.radians(15.0)) + (1 - np.sin(np.radians(15.0))) * rng.uniform(0, 1, N)
    sgn = np.where(rng.uniform(0, 1, N) < 0.5, -1.0, 1.0)
    T["b"] = np.degrees(np.arcsin(sb * sgn)); T["l"] = rng.uniform(0, 360, N)
    T["zn1"], T["zn2"] = rng.standard_normal((N, 3)), rng.standard_normal((N, 3))
    T["zv"] = rng.standard_normal((N, 3))
    T["rch"] = rng.choice(rchance_250(), N)
    T["order"] = rng.permutation(N)
    T["vt_seed"] = int(rng.integers(0, 2 ** 62))
    return T


def _draw_x(rng, n):
    """the builder's inverse CDF of P(x) ~ x^-2.6 / sqrt(x^2 - 1), x >= 1 (vt_error_mc's draw_x, same table)."""
    xs = np.concatenate([1 + np.logspace(-8, 0, 4000), np.logspace(np.log10(2.0), 4, 4000)[1:]])
    pdf = xs ** -2.6 / np.sqrt(xs ** 2 - 1)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(xs))])
    cdf /= cdf[-1]
    return np.interp(rng.random(n), cdf, xs)


def vt_error(m1, m2, e1, e2, g1, g2, th_arcsec, rng, n_trials=212):
    """the maths of the builder's vt_error_mc for mock stars (diagonal covariances): std over trials of vtilde."""
    n = len(g1)
    th_rad = th_arcsec / 3600 * np.pi / 180
    w1, w2 = e1[:, 0] ** -2, e2[:, 0] ** -2
    trials = np.empty((n_trials, n))
    for t in range(n_trials):
        o1 = m1 + e1 * rng.standard_normal((n, 3))
        o2 = m2 + e2 * rng.standard_normal((n, 3))
        push = _draw_x(rng, n)
        plx = (w1 * o1[:, 0] + w2 * o2[:, 0]) / (w1 + w2)
        dbar = 1000 / plx
        rsky = th_rad * dbar
        dlos = rsky * np.sqrt(np.maximum(push ** 2 - 1, 0.0))
        sgn = rng.choice([-1.0, 1.0], n)
        dd1, dd2 = dbar + sgn * dlos / 2, dbar - sgn * dlos / 2
        Ma = wbp.mass_of_MG(g1 - 5 * np.log10(dd1 / 10)) * (1 + 0.055 * rng.standard_normal(n))
        Mb = wbp.mass_of_MG(g2 - 5 * np.log10(dd2 / 10)) * (1 + 0.055 * rng.standard_normal(n))
        vx = 4.74047 * (o1[:, 1] * dd1 - o2[:, 1] * dd2) / 1000
        vy = 4.74047 * (o1[:, 2] * dd1 - o2[:, 2] * dd2) / 1000
        vc = np.sqrt(G * (Ma + Mb) * MSUN / (rsky * 206265 * AU)) / 1e3
        trials[t] = np.hypot(vx, vy) / vc
    return np.std(trials, axis=0)


def boost_pop(hyp, T):
    if hyp.startswith("H0"):
        return None
    name, foot = hyp.split("_", 1)
    a0 = H.FOOT[foot]
    r3d = np.linalg.norm(T["r3"], axis=0)
    gt = G * T["Mt"] * MSUN / r3d ** 2
    if name in ("T", "H1a"):
        return wbp.gamma_of_y(gt / a0, H.T_F[foot] if name == "T" else M.H1A, wbp.y_extN(a0))
    if name == "H2":
        return np.sqrt(np.maximum(M.a5()["B_M1"](foot, r3d, T["Mt"] * MSUN, None, avg=True), 0.0))
    raise ValueError(hyp)


def observe(T, hyp, fpm=1.0, n_target=N_TARGET, with_flow=False, boost=None, sel=None):
    """builder observables, cuts and the 18,000-pair catalogue of one hypothesis on shell draws T.  boost (array) overrides the
    hypothesis's velocity factor; sel (indices) skips the selection and returns those pairs (scoring-script twins only)."""
    M1, M2, Mt, d, r3, v3 = T["M1"], T["M2"], T["Mt"], T["d"], T["r3"], T["v3"]
    N = len(d)
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.); G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    ep1 = ERR_SCALE * wbp.sigma_plx(G1, True); ep2 = ERR_SCALE * wbp.sigma_plx(G2, True)
    em1 = ERR_SCALE * wbp.sigma_pm(G1, True); em2 = ERR_SCALE * wbp.sigma_pm(G2, True)
    bst = boost if boost is not None else boost_pop(hyp, T)
    vrel = v3[:2] * (1.0 if bst is None else bst)                         # m/s, star 2 relative to star 1, (E, N)
    s_proj = np.hypot(r3[0], r3[1])
    zpc = r3[2] / PC
    d1t, d2t = d - zpc / 2, d + zpc / 2
    k = 4.74047 * d / 1000
    mE, mN, vr = M.systemic_draw(T["l"], T["b"], d, T["zv"])
    thr = s_proj / (d * PC)
    ePA = r3[:2] / s_proj
    pm1 = np.stack([mE * d / d1t, mN * d / d1t]) - (M2 / Mt) * vrel / 1e3 / k
    pm2 = np.stack([mE * d / d2t, mN * d / d2t]) + (M1 / Mt) * vrel / 1e3 / k - vr * thr * ePA / k
    p1 = 1000 / d1t + ep1 * T["zn1"][:, 0]; p2 = 1000 / d2t + ep2 * T["zn2"][:, 0]
    pm1 = pm1 + fpm * em1 * T["zn1"][:, 1:].T; pm2 = pm2 + fpm * em2 * T["zn2"][:, 1:].T
    th = (s_proj / AU) / d                                                  # arcsec
    with np.errstate(invalid="ignore", divide="ignore"):
        dist = 0.5 * (1000 / p1 + 1000 / p2)
        sep_au = 1000 / p1 * th
        Mo1 = wbp.mass_of_MG(G1 - 5 * np.log10(dist / 10)); Mo2 = wbp.mass_of_MG(G2 - 5 * np.log10(dist / 10))
        vsky = 4.74047 * np.hypot(pm1[0] - pm2[0], pm1[1] - pm2[1]) * dist / 1000
        vc = np.sqrt(G * (Mo1 + Mo2) * MSUN / (sep_au * AU)) / 1e3
        vt = vsky / vc
        d1o, d2o = 1000 / p1, 1000 / p2
        sd = np.hypot(1000 * ep1 / p1 ** 2, 1000 * ep2 / p2 ** 2)
    cuts = [("G<17 both", (G1 < 17) & (G2 < 17)),
            ("plx S/N>=40 both", (p1 / ep1 >= 40) & (p2 / ep2 >= 40)),
            ("250<=d<500", (dist >= D_IN) & (dist < D_OUT)),
            ("plx consistency", np.abs(d1o - d2o) < np.minimum(4 * sd, 8)),
            ("2<s<30 kAU", (sep_au > 2000) & (sep_au < 30000)),
            ("mass range", (Mo1 + Mo2 > 0.464) & (Mo1 + Mo2 < 4.31))]
    keep = np.ones(N, bool); flow = []
    for nm, m in cuts:
        keep &= m; flow.append((nm, int(keep.sum())))
    # the vtilde-error cut, evaluated on the candidates in the realisation's fixed random order (chunks, until n_target pass);
    # the candidate set before this cut does not depend on the hypothesis, and the trial stream is the same, so hypotheses are paired
    cand = T["order"][keep[T["order"]]]
    vrng = np.random.default_rng(T["vt_seed"])
    passed, done, n_ev = [], 0, 0
    if sel is not None:
        passed, done, n_target = list(sel), len(cand), len(sel)
    while done < len(cand) and len(passed) < n_target:
        idx = cand[done:done + max(int(1.15 * (n_target - len(passed))), 2000)]
        done += len(idx)
        m1 = np.vstack([p1[idx], pm1[0][idx], pm1[1][idx]]).T; m2 = np.vstack([p2[idx], pm2[0][idx], pm2[1][idx]]).T
        e1 = np.vstack([ep1[idx], em1[idx], em1[idx]]).T; e2 = np.vstack([ep2[idx], em2[idx], em2[idx]]).T
        sig_vt = vt_error(m1, m2, e1, e2, G1[idx], G2[idx], th[idx], vrng)
        okv = sig_vt <= 0.1 * np.maximum(1.0, vt[idx] / 2)
        passed.extend(idx[okv].tolist()); n_ev += len(idx)
    flow.append(("vtilde error (evaluated / passed)", n_ev, len(passed)))
    if len(passed) < n_target:
        raise RuntimeError(f"only {len(passed)} pairs pass; raise N_DRAW")
    sel = np.array(passed[:n_target])
    pass_frac_vt = len(passed) / max(n_ev, 1) if n_ev else float("nan")
    pa = np.degrees(np.arctan2(r3[0], r3[1])) % 360
    cat = {"sep_kAU": sep_au[sel] / 1e3, "v_perp_kms": vsky[sel], "M1_msun": Mo1[sel], "M2_msun": Mo2[sel], "d_pc": dist[sel],
           "l_gal": T["l"][sel], "b_gal": T["b"][sel], "pa_deg": pa[sel], "source_id1": 2 * sel.astype(np.int64) + 1,
           "source_id2": 2 * sel.astype(np.int64) + 2, "R_chance": T["rch"][sel]}
    star = {"parallax1": p1[sel], "parallax2": p2[sel], "parallax_error1": ep1[sel], "parallax_error2": ep2[sel],
            "pmra_error1": em1[sel], "pmra_error2": em2[sel], "pmdec_error1": em1[sel], "pmdec_error2": em2[sel],
            "pmra_pmdec_corr1": np.zeros(len(sel)), "pmra_pmdec_corr2": np.zeros(len(sel)), "r_pa1": np.zeros(len(sel)),
            "r_pa2": np.zeros(len(sel)), "r_pd1": np.zeros(len(sel)), "r_pd2": np.zeros(len(sel)),
            "phot_g_mean_mag1": G1[sel], "phot_g_mean_mag2": G2[sel]}
    out = dict(cat=cat, star=star, n_pass=(int(round(int(keep.sum()) * pass_frac_vt)) if np.isfinite(pass_frac_vt) else int(len(sel))), n_draw=N, n_cand=int(keep.sum()), vt_pass_frac=pass_frac_vt)
    if with_flow:
        out["flow"] = flow
    return out


def cat_arrays(cat):
    """(s, gN, vtilde) of a catalogue dict exactly as ingest_csv / DP8 compute them from the CSV columns."""
    s = cat["sep_kAU"]; Mt = cat["M1_msun"] + cat["M2_msun"]
    sm = s * KAU
    return s, G * Mt * MSUN / sm ** 2, cat["v_perp_kms"] * 1e3 / np.sqrt(G * Mt * MSUN / sm)


def write_catalogue(cat, path, cols=("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1",
                                     "source_id2", "R_chance"), extra=None):
    allc = list(cols) + (list(extra) if extra else [])
    src = dict(cat); src.update(extra or {})
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(allc)
        for i in range(len(cat["sep_kAU"])):
            w.writerow([int(src[c][i]) if c.startswith("source_id") else repr(float(src[c][i])) for c in allc])


def write_star_npz(star, cat, path_a, path_c):
    """a stage_A-like npz (error columns only) and a correlation npz for mock stars, keyed by the mock source ids."""
    sid = np.concatenate([cat["source_id1"], cat["source_id2"]])
    A = {"source_id": sid}
    for f in M.ERR_KEYS:
        A[f] = np.concatenate([star[f + "1"], star[f + "2"]])
    np.savez(path_a, **A)
    np.savez(path_c, source_id=sid, parallax_pmra_corr=np.concatenate([star["r_pa1"], star["r_pa2"]]),
             parallax_pmdec_corr=np.concatenate([star["r_pd1"], star["r_pd2"]]))


# ---------------------------------------------------------------- planning predictions
def plan_job(k):
    T = shell_draw(N_DRAW, np.random.default_rng(PLAN_SEED0 + k))
    frng = np.random.default_rng(PLAN_SEED0 + 50_000 + k)
    out = {}
    for hyp in HYPS_PLAN:
        ob = observe(T, hyp, fpm=M.hyp_fpm(hyp), with_flow=(hyp == "H0_f1.0"))
        s, gN, vt = cat_arrays(ob["cat"])
        r = {"rb": H.rb_stat(s, vt)["wmean"], "gamma": {f: H.gamma_fit(gN, vt, f, frng)[:2] for f in M.hyp_foots(hyp)},
             "n_pass": ob["n_pass"]}
        if hyp == "H0_f1.0":
            r["flow"] = ob["flow"]
            c = ob["cat"]
            r["median_Mt"] = float(np.median(c["M1_msun"] + c["M2_msun"]))
            r["median_d"] = float(np.median(c["d_pc"]))
            eta = 4.74047 * np.sqrt(0.5 * (2 * ob["star"]["pmra_error1"] ** 2 + 2 * ob["star"]["pmra_error2"] ** 2)) * c["d_pc"] / 1000
            r["median_sig_vt_pm"] = float(np.median(eta / (np.sqrt(G * (c["M1_msun"] + c["M2_msun"]) * MSUN / (c["sep_kAU"] * KAU)) / 1e3)))
            r["rungs"] = {}
            for rn, rm in (("V1 R_chance < 0.001", c["R_chance"] < 0.001), ("V2 sep 3-20 kAU", (c["sep_kAU"] >= 3) & (c["sep_kAU"] < 20))):
                r["rungs"][rn] = {"rb": H.rb_stat(s, vt, rm, nmin=M.RUNG_NMIN)["wmean"] - H.rb_stat(s, vt, None, nmin=M.RUNG_NMIN)["wmean"],
                                  "gamma": {f: H.gamma_fit(gN, vt, f, frng, rm)[0] - r["gamma"][f][0] for f in FOOTS}}
        out[hyp] = r
    return out


def plan(R=64, nproc=4):
    t0 = time.time()
    lines, RES = [], {}
    P = lambda s_: (print(s_, flush=True), lines.append(s_))
    P("DR4CS1 mock SHELL population: S4-type PLANNING predictions (250 <= d < 500 pc; mock pairs only; no shell star exists or is read). "
      + H.HDR)
    ok0 = k0(); RES["K0"] = ok0
    H.models(); H.dp8_model(); [M.a5()["solver_m1"](f) for f in FOOTS]
    rch = rchance_250()
    S = M.load_star_errors(os.path.join(H.ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz"),
                           os.path.join(H.ROOT, "real_research/data/widebinaries/dr4_extract/stage_G_corr_primary.npz"),
                           *[M.read_cols(H.CAT250, ("source_id1", "source_id2"))[k] for k in ("source_id1", "source_id2")])
    rp = np.median(np.concatenate([S["parallax_error1"] / wbp.sigma_plx(S["phot_g_mean_mag1"], True),
                                   S["parallax_error2"] / wbp.sigma_plx(S["phot_g_mean_mag2"], True)]))
    rm = np.median(np.concatenate([0.5 * (S["pmra_error1"] + S["pmdec_error1"]) / wbp.sigma_pm(S["phot_g_mean_mag1"], True),
                                   0.5 * (S["pmra_error2"] + S["pmdec_error2"]) / wbp.sigma_pm(S["phot_g_mean_mag2"], True)]))
    RES["error_ratio_250pc"] = dict(parallax=float(rp), pm=float(rm), applied=ERR_SCALE)
    P(f"  error tables x {ERR_SCALE} (draft 3.1, D-CS1-15); 250 pc catalogue median real/table ratio: parallax {rp:.3f}, pm {rm:.3f} (information)")
    P(f"  R = {R} population realisations, {N_DRAW:,d} draws each, N = {N_TARGET:,d} pairs per mock; seeds {PLAN_SEED0} + k")
    with mp.get_context("fork").Pool(nproc) as Pp:
        raw = []
        for i, x in enumerate(Pp.imap(plan_job, range(R))):
            raw.append(x)
            if (i + 1) % 8 == 0:
                P(f"    realisation {i + 1}/{R} ({time.time() - t0:.0f} s)")
    agg = lambda v: M._agg(v)
    fl = raw[0]["H0_f1.0"]["flow"]
    npass = np.array([r["H0_f1.0"]["n_pass"] for r in raw])
    P(f"  cut flow (realisation 0, of {N_DRAW:,d} draws over 225-540 pc): " + "; ".join(f"{x[0]} " + " / ".join(f"{v:,d}" for v in x[1:]) for x in fl))
    vol = (D_OUT ** 3 - D_IN ** 3) / (D_HI ** 3 - D_LO ** 3)
    P(f"  pairs passing per realisation (vtilde-error pass rate applied to all candidates) {npass.mean():,.0f} (SD {npass.std(ddof=1):.0f}); the 250-500 pc volume is {vol:.3f} of the drawn "
      f"volume; planning count (cs1_power.out, 1/Vmax, R sample upper bound) {PLANNING_COUNT:,d}; mocks use N = {N_TARGET:,d}")
    P(f"  median M_tot {np.mean([r['H0_f1.0']['median_Mt'] for r in raw]):.3f} Msun; median d {np.mean([r['H0_f1.0']['median_d'] for r in raw]):.1f} pc; "
      f"median pm-noise index sigma(vtilde)_pm {np.mean([r['H0_f1.0']['median_sig_vt_pm'] for r in raw]):.4f}")
    PR = {"gamma": {}, "rb": {}}
    for hyp in HYPS_PLAN:
        PR["gamma"][hyp] = {f: agg([r[hyp]["gamma"][f][0] for r in raw]) for f in M.hyp_foots(hyp)}
        PR["gamma"][hyp + "_sigma_fit"] = {f: agg([r[hyp]["gamma"][f][1] for r in raw]) for f in M.hyp_foots(hyp)}
        PR["rb"][hyp] = agg([r[hyp]["rb"] for r in raw])
    rungs = {rn: {"gamma": {f: agg([r["H0_f1.0"]["rungs"][rn]["gamma"][f] for r in raw]) for f in FOOTS},
                  "rb": agg([r["H0_f1.0"]["rungs"][rn]["rb"] for r in raw])} for rn in raw[0]["H0_f1.0"]["rungs"]}
    RES.update(R=R, n_target=N_TARGET, n_draw=N_DRAW, flow_r0=fl, n_pass=agg(npass), planning_count=PLANNING_COUNT, predictions=PR, rungs=rungs)
    P("\n  PLANNING PREDICTIONS for the mock shell population (mean over realisations, realisation SD in brackets; S7's per-pair "
      "predictions on the real catalogue replace these):")
    P(f"  {'footing':9s} {'gamma_N':>17s} {'gamma_N f1.3':>17s} {'T_f':>7s} {'T_prime_f':>17s} {'H1a':>17s} {'H2':>17s} {'sigma_fit(H0)':>13s}")
    for f in FOOTS:
        g = lambda h: PR["gamma"][h][f]
        P(f"  {f:9s} {g('H0_f1.0')['mean']:.4f} ({g('H0_f1.0')['sd']:.4f})  {g('H0_f1.3')['mean']:.4f} ({g('H0_f1.3')['sd']:.4f})  {H.T_F[f]:.4f} "
          f"{g('T_' + f)['mean']:.4f} ({g('T_' + f)['sd']:.4f})  {g('H1a_' + f)['mean']:.4f} ({g('H1a_' + f)['sd']:.4f})  "
          f"{g('H2_' + f)['mean']:.4f} ({g('H2_' + f)['sd']:.4f})  {PR['gamma']['H0_f1.0_sigma_fit'][f]['mean']:.4f}")
    P(f"  {'r_b':9s} rb_N {PR['rb']['H0_f1.0']['mean']:+.4f} ({PR['rb']['H0_f1.0']['sd']:.4f}); f1.3 {PR['rb']['H0_f1.3']['mean']:+.4f}; "
      + "; ".join(f"{h} {PR['rb'][h]['mean']:+.4f} ({PR['rb'][h]['sd']:.4f})" for h in HYPS_PLAN[2:]))
    for rn, rr in rungs.items():
        P(f"  rung {rn:22s} H0 shift canonical {rr['gamma']['canonical']['mean']:+.4f} +- {rr['gamma']['canonical']['sd']:.4f}; alt "
          f"{rr['gamma']['alt']['mean']:+.4f} +- {rr['gamma']['alt']['sd']:.4f}; r_b {rr['rb']['mean']:+.5f} +- {rr['rb']['sd']:.5f} (mean +- realisation SD)")
    P(f"\nwall {time.time() - t0:.0f} s. Planning numbers for a MOCK population; not predictions for the real catalogue. " + H.HDR)
    json.dump(RES, open(os.path.join(HERE, "cs1_shell_popmocks.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "cs1_shell_popmocks.out"), "w").write("\n".join(lines) + "\n")
    return 0 if ok0 else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--k0", action="store_true"); ap.add_argument("--plan", action="store_true")
    ap.add_argument("--R", type=int, default=64); ap.add_argument("--nproc", type=int, default=4)
    a = ap.parse_args()
    if a.k0:
        sys.exit(0 if k0() else 1)
    if a.plan:
        sys.exit(plan(a.R, a.nproc))
    ap.print_help()
