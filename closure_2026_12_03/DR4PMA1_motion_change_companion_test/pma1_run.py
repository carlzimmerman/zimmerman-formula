#!/usr/bin/env python3
"""DR4PMA1 steps 4-5 and twins (criteria FROZEN_CRITERIA.md, committed alone first, c54187686a).
Imports DR4HC1 / DR4NZ1 machinery unchanged (DP8's registered r_b, the frozen pipeline's gamma fit, Newton + noise mocks on the
catalogue's own pairs with each star's real covariance). Reads the detector from the scratch written by pma1_build.py.
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled;
adopts nothing. Nothing here says the data confirm, support or rule out a theory of gravity.
  nice -n 10 python3 -B pma1_run.py [--R 64] [--nproc 3]
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics"))
import hc1_run as hc  # noqa: E402  (read-only import; it imports nz1_run, which disables sockets)

nz, wbp, dp8 = hc.nz, hc.wbp, hc.dp8
G, MSUN, KAU = nz.G, nz.MSUN, nz.KAU
FOOT = ("canonical", "alt")
CAT, EXT = nz.CAT, nz.EXT
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/pma1")
QUIET = 1.1774
RUWE_EDGE = 1.0127
MSPLIT = nz.MSPLIT
GL = {}


def gfit(vt, gN, m, f, rng):
    """nz.gfit; a fit whose chi2 curve has no point within 1 of the minimum (tiny groups) returns NaN (reported as no fit)"""
    try:
        return nz.gfit(vt, gN, m, f, rng)
    except ValueError:
        return (float("nan"), float("nan"), float("nan"))


def realisation(r):
    c, star, pool, subs = GL["c"], GL["star"], GL["pool"], GL["subsets"]
    n = len(c["sep_kAU"])
    rng = np.random.default_rng(nz.SEED0 + r)                     # NZ1 / HC1 stream: orbits, then z1, z2
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    out = {"rb": {}, "gamma": {}, "t2": {}, "dr3": {}}
    sk, vt, gN, vscale = hc.mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2)
    for sn, m in subs.items():
        out["rb"][sn] = hc.rb_fast(sk, vt, m).tolist()
    frng = np.random.default_rng(10_000 + r)
    for f in FOOT:
        out["gamma"][f] = {sn: gfit(vt, gN, subs[sn], f, frng)[0] for sn in GL["gamma_subsets"]}
    # T2: 0.2 km/s per axis on the T3 pairs
    g3 = np.random.default_rng(20_000 + r).standard_normal((n, 3))
    sel = subs["T3"].astype(float)
    sk2, vt2, _, _ = hc.mock_obs(c, star, GL["L1"], GL["L2"], oi, pool, z1, z2, 0.2 * g3[:, 0] * sel, 0.2 * g3[:, 1] * sel)
    out["t2"] = {sn: hc.rb_fast(sk2, vt2, subs[sn]).tolist() for sn in ("T1", "T2", "T3")}
    # step 5: the same sky seen with DR3 proper-motion errors
    sk3, vt3, gN3, _ = hc.mock_obs(c, GL["star3"], GL["L31"], GL["L32"], oi, pool, z1, z2)
    out["dr3"]["rb"] = {sn: hc.rb_fast(sk3, vt3, subs[sn]).tolist() for sn in ("all", "QP1", "QP2", "QP3")}
    out["dr3"]["gamma"] = {f: gfit(vt3, gN3, subs["all"], f, np.random.default_rng(40_000 + r))[0] for f in FOOT}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=64)
    ap.add_argument("--nproc", type=int, default=3)
    a = ap.parse_args()
    t0 = time.time()
    S = np.load(os.path.join(EXT, "stage_A.npz")); S = {k: S[k] for k in S.files}
    o = np.argsort(S["source_id"], kind="stable")
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz"))
    c, star, meta = hc.load_pairs(CAT, S, o, cz)
    del S
    n = meta["n"]
    Z = np.load(os.path.join(SCR, "pma1_stars.npz"))
    zs = Z["source_id"]
    k1, k2 = np.searchsorted(zs, c["sid1"]), np.searchsorted(zs, c["sid2"])
    K2 = bool(np.all(zs[k1] == c["sid1"]) and np.all(zs[k2] == c["sid2"]))
    S1, S2 = Z["S"][k1], Z["S"][k2]
    pct = np.load(os.path.join(SCR, "pma1_pct.npy"))
    Sp = np.maximum(S1, S2); Pp = np.maximum(pct[k1], pct[k2])
    Mt = c["M1_msun"] + c["M2_msun"]
    vcirc = np.sqrt(G * Mt * MSUN / (c["sep_kAU"] * KAU)) / 1e3
    dvmax = np.maximum(Z["dv_kms"][k1], Z["dv_kms"][k2])
    rmax = np.fmax(star["ruwe1"], star["ruwe2"])
    clean, low = rmax <= RUWE_EDGE, Mt < MSPLIT
    Gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])

    def groups(base, tag):
        out = {}
        q1, q2 = np.quantile(Sp[base], [1 / 3, 2 / 3])
        out[tag + "Q"] = base & (S1 < QUIET) & (S2 < QUIET)
        out[tag + "NQ"] = base & ~((S1 < QUIET) & (S2 < QUIET))
        out[tag + "T1"] = base & (Sp <= q1); out[tag + "T2"] = base & (Sp > q1) & (Sp <= q2); out[tag + "T3"] = base & (Sp > q2)
        out[tag + "X3"] = base & (Sp > 3); out[tag + "B3"] = base & (Sp <= 3)
        return out, [float(q1), float(q2)]
    subsets = {"all": np.ones(n, bool)}
    g0, e0 = groups(np.ones(n, bool), ""); subsets.update(g0)
    gR, eR = groups(clean, "R_"); subsets.update(gR); subsets["R_all"] = clean
    gL, eL = groups(low, "L_"); subsets.update(gL); subsets["L_all"] = low
    p1, p2 = np.quantile(Pp, [1 / 3, 2 / 3])
    subsets["P1"], subsets["P2"], subsets["P3"] = Pp <= p1, (Pp > p1) & (Pp <= p2), Pp > p2
    # T1 shuffles within fainter-star G bins of 0.5 mag
    gbin = np.floor(Gf / 0.5).astype(int)
    for seed in range(11, 31):
        rr = np.random.default_rng(seed)
        sh = Sp.copy()
        for g in np.unique(gbin):
            ii = np.where(gbin == g)[0]
            sh[ii] = rr.permutation(Sp[ii])
        qq1, qq2 = np.quantile(sh, [1 / 3, 2 / 3])
        subsets[f"sh{seed}_T1"], subsets[f"sh{seed}_T3"] = sh <= qq1, sh > qq2
    # ---------------- step 5: DR3 relative motions
    pm3 = {t: (Z["pm3a"][k], Z["pm3d"][k]) for t, k in (("1", k1), ("2", k2))}
    pm4 = {t: (Z["pm4a"][k], Z["pm4d"][k]) for t, k in (("1", k1), ("2", k2))}
    r4 = np.hypot(pm4["1"][0] - pm4["2"][0], pm4["1"][1] - pm4["2"][1])
    r3 = np.hypot(pm3["1"][0] - pm3["2"][0], pm3["1"][1] - pm3["2"][1])
    v4_check = 4.74047 * r4 * c["d_pc"] / 1000
    K5 = float(np.mean(np.abs(v4_check / c["v_perp_kms"] - 1) < 1e-3))
    ratio = r3 / r4
    dE = Z["eE"][k1] - Z["eE"][k2]; dN = Z["eN"][k1] - Z["eN"][k2]
    def cov(k):
        sa, sd, rr_ = Z["cov3"][0][k], Z["cov3"][1][k], np.nan_to_num(Z["cov3"][2][k])
        kk = Z["kscale"][k]
        return kk * sa ** 2, kk * sd ** 2, kk * rr_ * sa * sd
    a1, d1, x1 = cov(k1); a2, d2, x2 = cov(k2)
    A_, D_, X_ = a1 + a2, d1 + d2, x1 + x2
    chi2p = (dE ** 2 * D_ - 2 * dE * dN * X_ + dN ** 2 * A_) / (A_ * D_ - X_ ** 2)
    Qp = np.sqrt(chi2p)
    dvrel = 4.74047 * np.hypot(dE, dN) * c["d_pc"] / 1000
    qp1, qp2 = np.quantile(Qp, [1 / 3, 2 / 3])
    subsets["QP1"], subsets["QP2"], subsets["QP3"] = Qp <= qp1, (Qp > qp1) & (Qp <= qp2), Qp > qp2
    star3 = dict(star)
    for t, k in (("1", k1), ("2", k2)):
        star3["pmra_error" + t] = Z["cov3"][0][k].astype(float); star3["pmdec_error" + t] = Z["cov3"][1][k].astype(float)
        star3["pmra_pmdec_corr" + t] = np.nan_to_num(Z["cov3"][2][k]).astype(float)
        star3["r_pa" + t] = np.zeros(n); star3["r_pd" + t] = np.zeros(n)
    # ---------------- machinery (as DR4HC1)
    _, skm, vt1 = dp8.model_population()
    hc.GL["mmed"] = []
    for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:]):
        mm = (skm >= lo) & (skm < hi) & (vt1 < wbp.VTCAP)
        hc.GL["mmed"].append(float(np.median(vt1[mm])))
    nz.GL["skm"], nz.GL["vt1"] = skm, vt1
    nz.GL["mod"] = nz.build_models()
    pool = hc.orbit_pool_vz(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    L1, L2 = nz.chol(star, "1"), nz.chol(star, "2")
    L31, L32 = nz.chol(star3, "1"), nz.chol(star3, "2")
    rng = np.random.default_rng(nz.SEED0)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng); z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)); zm = rng.standard_normal((2, n))
    A_m = nz.mock_observables(c, star, L1, L2, oi, pool, z1, z2, zm, nz.VARIANTS["f1.0"])
    B_m = hc.mock_obs(c, star, L1, L2, oi, pool, z1, z2)
    mock_identity = bool(all(np.array_equal(x, y) for x, y in zip(A_m, B_m[:3])))
    # ---------------- data
    s_d, vt_d = dp8.read_catalogue(CAT)
    gN_d, vt_i, _ = wbp.ingest_csv(CAT)
    gamma_subsets = ["all", "Q", "NQ", "T1", "T2", "T3", "X3", "B3", "R_all", "R_Q", "R_T1", "R_T3", "L_all", "L_Q", "L_T1", "L_T3",
                     "P1", "P3", "QP1", "QP3"]
    gamma_subsets = [s for s in gamma_subsets if subsets[s].sum() >= 50]
    data = {}
    for sn, m in subsets.items():
        rows = dp8.sepbins_data(s_d[m], vt_d[m], skm, vt1)
        rb = [r["ratio"] for r in rows]; sg = [r["sig_med"] for r in rows]
        data[sn] = dict(n=int(m.sum()), rb=rb, sig=sg, nb=[r["n"] for r in rows], wm=hc.wmean(rb, sg))
        if sn in gamma_subsets:
            data[sn]["gamma"] = {f: gfit(vt_i, gN_d, m, f, np.random.default_rng(1)) for f in FOOT}
    full = dp8.sepbins_data(s_d, vt_d, skm, vt1)
    K1 = bool(all(abs(round(r["ratio"], 4) - x) < 5e-5 for r, x in zip(full, nz.REG_RB)))
    fast_identity = bool(np.allclose(hc.rb_fast(s_d, vt_d, np.ones(n, bool)), [r["ratio"] for r in full], atol=1e-12))
    # DR3-motion data (same distance, masses, separation)
    vt3_d = vt_d * ratio; vt3_i = vt_i * ratio
    same_order = bool(np.allclose(vt_d, vt_i))
    d3 = {}
    for sn in ("all", "QP1", "QP2", "QP3"):
        m = subsets[sn]
        rows = dp8.sepbins_data(s_d[m], vt3_d[m], skm, vt1)
        rb = [r["ratio"] for r in rows]; sg = [r["sig_med"] for r in rows]
        d3[sn] = dict(n=int(m.sum()), rb=rb, sig=sg, nb=[r["n"] for r in rows], wm=hc.wmean(rb, sg))
    d3["all"]["gamma"] = {f: gfit(vt3_i, gN_d, subsets["all"], f, np.random.default_rng(1)) for f in FOOT}
    step5 = dict(K5_frac=K5, vt_order_identity=same_order, Qp_med=float(np.median(Qp)), Qp_f3=float(np.mean(Qp > 3)),
                 Qp_width=float(1.4826 * np.median(np.abs(Qp - np.median(Qp)))), Qp_terciles=[float(qp1), float(qp2)],
                 dvrel_kms_pct=np.percentile(dvrel, [50, 90, 99]).tolist(), dvrel_over_vcirc_med=float(np.median(dvrel / vcirc)),
                 vt3_over_vt4_med=float(np.median(ratio)), vt3_over_vt4_pct=np.percentile(ratio, [5, 25, 50, 75, 95]).tolist(),
                 spearman_Qp_vt4=float(__import__("scipy.stats", fromlist=["spearmanr"]).spearmanr(Qp, vt_d)[0]),
                 spearman_Sp_vt4=float(__import__("scipy.stats", fromlist=["spearmanr"]).spearmanr(Sp, vt_d)[0]))
    # the pairs that carry the excess: vtilde above the Newton model's 90th percentile in its bin -> their Q_pair
    hi_v = np.zeros(n, bool)
    for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:]):
        mm = (skm >= lo) & (skm < hi) & (vt1 < wbp.VTCAP)
        q90 = np.quantile(vt1[mm], 0.9)
        md = (s_d >= lo) & (s_d < hi)
        hi_v |= md & (vt_d > q90)
    step5["n_hi_v"] = int(hi_v.sum()); step5["frac_hi_v"] = float(hi_v.mean())
    step5["Qp_f3_hi_v"] = float(np.mean(Qp[hi_v] > 3)); step5["Qp_f3_rest"] = float(np.mean(Qp[~hi_v] > 3))
    step5["Qp_med_hi_v"] = float(np.median(Qp[hi_v])); step5["Qp_med_rest"] = float(np.median(Qp[~hi_v]))
    step5["Sp_med_hi_v"] = float(np.median(Sp[hi_v])); step5["Sp_med_rest"] = float(np.median(Sp[~hi_v]))
    print(f"[checks] K1 {K1}; K2 {K2}; mock identity {mock_identity}; fast identity {fast_identity}; K5 {K5:.4f}; ({time.time()-t0:.0f} s)", flush=True)
    # ---------------- mocks
    GL.update(c=c, star=star, star3=star3, pool=pool, L1=L1, L2=L2, L31=L31, L32=L32, subsets=subsets, gamma_subsets=gamma_subsets)
    res = []
    with mp.get_context("fork").Pool(a.nproc) as Pp_:
        for i, x in enumerate(Pp_.imap(realisation, range(a.R))):
            res.append(x)
            if (i + 1) % 8 == 0:
                print(f"  realisation {i + 1}/{a.R} ({time.time() - t0:.0f} s)", flush=True)
    meta2 = dict(n=n, R=a.R, terciles=e0, terciles_R=eR, terciles_L=eL, P_terciles=[float(p1), float(p2)],
                 n_subsets={k: int(v.sum()) for k, v in subsets.items() if not k.startswith("sh")}, gamma_subsets=gamma_subsets,
                 dvmax_over_vcirc_med={g: float(np.median(dvmax[subsets[g]] / vcirc[subsets[g]])) for g in ("Q", "T1", "T2", "T3", "X3")},
                 dvmax_kms_med={g: float(np.median(dvmax[subsets[g]])) for g in ("Q", "T1", "T2", "T3", "X3")},
                 group_means={g: dict(G_faint=float(np.median(Gf[subsets[g]])), d=float(np.median(c["d_pc"][subsets[g]])),
                                      Mt=float(np.median(Mt[subsets[g]])), ruwe=float(np.median(rmax[subsets[g]]))) for g in ("Q", "T1", "T2", "T3", "X3")})
    json.dump(dict(data=data, d3=d3, step5=step5, res=res, meta=meta2,
                   checks=dict(K1=K1, K2=K2, mock_identity=mock_identity, fast_identity=fast_identity, K5=K5 >= 0.99)),
              open(os.path.join(SCR, "pma1_raw.json"), "w"))
    print(f"[done] ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
