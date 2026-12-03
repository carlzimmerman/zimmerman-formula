#!/usr/bin/env python3
"""DR4SR1 skies (criteria FROZEN_CRITERIA.md, committed alone first as b5e44965e6).

POST HOC on post hoc, information only.  Reuses DR4SX1's sample U and its mock machinery (sx1_run.py imported, never edited;
its boost_add is wrapped in memory to add this lane's templates).  Produces: the data bootstrap (joint over pairs, 400),
main skies (R = 64, DR4SX1's seeds), calibration skies (200 per template), twin skies (20 per twin), checks K1-K5.
Every pair has d < 250 pc (asserted).  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B sr1_skies.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, os, re, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SX1 = os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau")
sys.path.insert(0, SX1)
import sx1_run as SR  # noqa: E402  (imports DR4CS1's cs1_mocks: socket guard, pipeline hash checks)
sys.path.pop(0)
CM, H, wbp, dp8, nz = SR.CM, SR.H, SR.wbp, SR.dp8, SR.nz
G, MSUN = SR.G, SR.MSUN
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sr1")
os.makedirs(SCR, exist_ok=True)
R_MAIN, N_CAL, N_TW, N_BOOT = 64, 200, 20, 400
SEED_CAL, SEED_TW, SEED_BOOT = 20261209000, 20261209900, 20261209500
BASE_SCALE = 1.038
G018_EDGES = [1.0, 3.0, 6.0, 10.0, 15.0, 22.0, 30.0]
G018_T = [1.0020, 1.0134, 1.0287, 1.0386, 1.0440, 1.0467]
_cen = np.sqrt(np.array(G018_EDGES[:-1]) * np.array(G018_EDGES[1:]))
G018_R = list(1.06 + 0.045 * np.log(_cen / _cen[0]) / np.log(_cen[-1] / _cen[0]))
S8_BREAK = 7.4
SX1_VI = {"H0": 0, "H0_flat": 2, "T_canonical": 4, "T_alt": 5, "H2_canonical": 6, "H2_alt": 7, "COMP": 8}
NEW = ["G018t", "G018r", "S8lo", "S8hi", "TP6_canonical", "TP0_canonical", "TP6_alt"]
MAIN_H = list(SX1_VI) + NEW
CAL_H = [h for h in MAIN_H if h != "H0_flat"]
TP_G = {"TP6_canonical": (1.0725, "canonical"), "TP0_canonical": (1.09, "canonical"), "TP6_alt": (1.09, "alt")}
SUBS = ("all", "clean", "top", "th4")
_orig_boost_add = SR.boost_add


def tab_factor(s, edges, vals, below=1.0):
    s = np.asarray(s, float)
    j = np.searchsorted(edges, s, "right") - 1
    out = np.where(j < 0, below, np.asarray(vals)[np.clip(j, 0, len(vals) - 1)])
    return out


def gamma_template(h, c, pool, oi):
    s = c["sep_kAU"]
    if h == "G018t":
        return tab_factor(s, G018_EDGES, G018_T)
    if h == "G018r":
        return tab_factor(s, G018_EDGES, G018_R)
    if h in ("S8lo", "S8hi"):
        return np.where(np.asarray(s) >= S8_BREAK, 1.047 if h == "S8lo" else 1.11, 1.0)
    if h in TP_G:
        g, f = TP_G[h]
        a0 = H.FOOT[f]
        Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
        r3 = CM.r3d_of(c, pool, oi)
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, g, wbp.y_extN(a0))
    raise ValueError(h)


def boost_add(h, c, pool, oi, cu, cx):
    if h in SX1_VI or h in ("TW2b",):
        return _orig_boost_add(h, c, pool, oi, cu, cx)
    if h == "TWa":
        return BASE_SCALE * gamma_template("G018t", c, pool, oi), None
    if h == "TWb":
        return np.full(len(c["sep_kAU"]), BASE_SCALE), None
    return gamma_template(h, c, pool, oi), None


SR.boost_add = boost_add


def run_skies(hyps, seeds, subtag, vi_of):
    out = {sn: {h: [] for h in hyps} for sn in list(SUBS) + ["all_I"]}
    t1 = time.time()
    for i, sd in enumerate(seeds):
        base = SR.base_draws(sd)
        for h in hyps:
            sk, vt, _ = SR.conditioned_sky(h, base, np.random.default_rng([sd, subtag, vi_of(h)]))
            r = SR.sky_rb(sk, vt)
            for sn in out:
                out[sn][h].append(r[sn])
        if (i + 1) % 10 == 0:
            print(f"    {i + 1}/{len(seeds)} skies ({time.time() - t1:.0f} s)", flush=True)
    return {sn: {h: np.array(v) for h, v in d.items()} for sn, d in out.items()}


def save(name, dd):
    flat = {f"{sn}|{h}": a for sn, d in dd.items() for h, a in d.items()}
    np.savez(os.path.join(SCR, name), **flat)


def load(name):
    p = os.path.join(SCR, name)
    if not os.path.exists(p):
        return None
    z = np.load(p)
    dd = {}
    for k in z.files:
        sn, h = k.split("|")
        dd.setdefault(sn, {})[h] = z[k]
    return dd


def main():
    t0 = time.time()
    log = {}
    rows = list(csv.DictReader(open(SR.CATU)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    assert np.all(c["d_pc"] < 250.0), "a pair at d >= 250 pc in sample U"
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    th_cat, ruwe_max = fcol("theta_arcsec"), fcol("ruwe_max")
    _, vt_d, _ = wbp.ingest_csv(SR.CATU)
    s_d = c["sep_kAU"]
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL = SR.GL
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])])
    GL["modmed_I"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_I[:-1], SR.EDGES_I[1:])])
    subsets = {"all": np.ones(n, bool), "clean": ruwe_max <= SR.RUWE_EDGES[0], "top": ruwe_max > SR.RUWE_EDGES[1], "th4": th_cat >= 4.0}
    GL["subsets"] = subsets
    sxr = json.load(open(os.path.join(SX1, "sx1_results.json")))
    # ---- measured r_b per subset (fast ratio, K5 of DR4SX1) and K2
    meas = {sn: SR.rb_fast(s_d, vt_d, m, GL["modmed_W"], SR.EDGES_W) for sn, m in subsets.items()}
    k2 = all(np.allclose(meas[sn], np.array(sxr["measured"][sn]["rb"], float), atol=1e-12, rtol=0, equal_nan=True) for sn in subsets)
    print(f"  K2 measured r_b equals DR4SX1's (all, clean, top, th4): {k2}", flush=True)
    # ---- K4 G018 table from the file
    txt = open(os.path.join(ROOT, "glm53_push/G018_dr4_binned_prediction.out")).read()
    tab = re.findall(r"^\s+(\d+)-(\d+)\s+\d+\s+(1\.\d{4})\s", txt, re.M)
    k4 = [float(x[2]) for x in tab[:6]] == G018_T and [int(x[0]) for x in tab[:6]] == [int(e) for e in G018_EDGES[:-1]]
    print(f"  K4 G018 table parsed from the file: {[(x[0] + '-' + x[1], x[2]) for x in tab[:6]]} -> {k4}", flush=True)
    print(f"  G018r per G018 bin: {[round(v, 4) for v in G018_R]}", flush=True)
    # ---- bootstrap (joint over the pairs of each subset)
    bp = os.path.join(SCR, "sr1_boot.npz")
    if os.path.exists(bp):
        boot = dict(np.load(bp))
    else:
        rngb = np.random.default_rng(SEED_BOOT)
        boot = {}
        for sn, m in subsets.items():
            idx = np.flatnonzero(m)
            B = np.empty((N_BOOT, len(SR.EDGES_W) - 1))
            for b in range(N_BOOT):
                j = idx[rngb.integers(0, len(idx), len(idx))]
                B[b] = SR.rb_fast(s_d[j], vt_d[j], np.ones(len(j), bool), GL["modmed_W"], SR.EDGES_W)
            boot[sn] = B
        np.savez(bp, **boot)
    print(f"  bootstrap done ({time.time() - t0:.0f} s)", flush=True)
    # ---- stars for mocks (as sx1_run.main)
    S = np.load(os.path.join(SR.EXT, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(SR.EXT, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec", "radial_velocity"):
            star[f + t] = np.asarray(S[f][k], float)
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del S
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    for f in SR.FOOTS:
        CM.a5()["solver_m1"](f)
    # ---- K3 generic declared shape equals cs1_mocks.boost_of
    b0 = SR.base_draws(SR.SEED0X)
    k3 = True
    for f in SR.FOOTS:
        TP_G["_k3"] = (H.T_F[f], f)
        a = gamma_template("_k3", c, GL["pool_thermal"], b0["oi_thermal"])
        b = CM.boost_of(f"T_{f}", c, GL["pool_thermal"], b0["oi_thermal"])
        k3 &= bool(np.array_equal(a, b))
    del TP_G["_k3"]
    print(f"  K3 generic declared shape at T_F equals cs1_mocks.boost_of: {k3}", flush=True)
    # ---- main skies
    main_ = load("sr1_main.npz")
    if main_ is None:
        print("  main skies (64 x %d)" % len(MAIN_H), flush=True)
        main_ = run_skies(MAIN_H, [SR.SEED0X + k for k in range(R_MAIN)], 77,
                          lambda h: SX1_VI[h] if h in SX1_VI else 100 + NEW.index(h))
        save("sr1_main.npz", main_)
    k1 = True
    kmax = 0.0
    for h in SX1_VI:
        mine = np.nanmean(main_["all"][h], 0)
        ref = np.array(sxr["predictions"]["all"][h]["mean"], float)
        kmax = max(kmax, float(np.nanmax(np.abs(mine - ref))))
        k1 &= bool(np.allclose(mine, ref, atol=1e-12, rtol=0))
    print(f"  K1 main-sky means equal DR4SX1's predictions for {list(SX1_VI)}: {k1} (max diff {kmax:.1e})", flush=True)
    # ---- calibration skies (chunks of 50, checkpointed)
    cal = {sn: {h: [] for h in CAL_H} for sn in list(SUBS) + ["all_I"]}
    for ch in range(N_CAL // 50):
        nm = f"sr1_cal_{ch}.npz"
        d = load(nm)
        if d is None:
            print(f"  calibration chunk {ch + 1}/{N_CAL // 50}", flush=True)
            d = run_skies(CAL_H, [SEED_CAL + 50 * ch + k for k in range(50)], 78, lambda h: CAL_H.index(h))
            save(nm, d)
        for sn in cal:
            for h in CAL_H:
                cal[sn][h].append(d[sn][h])
    # ---- twins
    tw = load("sr1_twins.npz")
    if tw is None:
        print("  twin skies", flush=True)
        tw = run_skies(["TWa", "TWb", "COMP"], [SEED_TW + k for k in range(N_TW)], 79, lambda h: ["TWa", "TWb", "COMP"].index(h))
        save("sr1_twins.npz", tw)
    log.update(K1=k1, K1_maxdiff=kmax, K2=bool(k2), K3=k3, K4=bool(k4), G018r=G018_R, wall_s=time.time() - t0,
               n_pairs=n, main_h=MAIN_H, cal_h=CAL_H)
    json.dump(log, open(os.path.join(SCR, "sr1_skies_log.json"), "w"), indent=1, default=float)
    np.savez(os.path.join(SCR, "sr1_meas.npz"), **{sn: v for sn, v in meas.items()})
    print(f"done ({time.time() - t0:.0f} s): K1 {k1}, K2 {k2}, K3 {k3}, K4 {k4}", flush=True)


if __name__ == "__main__":
    main()
