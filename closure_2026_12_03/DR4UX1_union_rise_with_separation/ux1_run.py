#!/usr/bin/env python3
"""DR4UX1 measurement, skies, fits, words and twins (criteria FROZEN_CRITERIA.md, committed alone first as 1423a414a5).

POST HOC, information only.  Sample V (the 250-500 pc shell's sample U, from ux1_build.py) measured with DR4SX1's machinery
(sx1_run imported, never edited; its conditioning function cut_ok replaced in memory by the same function with the distance
window 250 <= d < 500) and DR4SR1's templates (sr1_skies imported; its boost_add wrapped in memory for this lane's twins).
The 250 pc sample U's numbers are read from DR4SX1's sx1_results.json and DR4SR1's sr1_results.json (and DR4SR1's calibration
skies from its scratch, read-only).  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B ux1_run.py --scr <scratch dir>
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SR1_slight_rise_templates"))
import sr1_skies as SK  # noqa: E402  (imports sx1_run, which imports DR4CS1's cs1_mocks: socket guard, hash checks)
sys.path.pop(0)
SR, CM, H, wbp, dp8, nz = SK.SR, SK.CM, SK.H, SK.wbp, SK.dp8, SK.nz
from scipy.stats import chi2 as CHI2  # noqa: E402

SH = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell")
SEXT = os.path.join(SH, "side/real_research/data/widebinaries/dr4_extract")
SX1 = os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau")
SR1 = os.path.join(ROOT, "closure_2026_12_03/DR4SR1_slight_rise_templates")
SR1SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sr1")
LO, HI = 250.0, 500.0
R_MAIN, N_CAL, N_TW, N_BOOT = 64, 100, 20, 400
SEED_MAIN, SEED_CAL, SEED_TW, SEED_BOOT = 20261213000, 20261213100, 20261213900, 20261213500
HYPS = ["H0", "T_canonical", "T_alt", "H2_canonical", "H2_alt", "COMP", "TP6_canonical", "TP6_alt", "G018t"]
CLOSE, MID, FAR = list(range(0, 5)), list(range(5, 12)), list(range(12, 15))
FB = list(range(12))
FOOTS = ("canonical", "alt")
TPL = {"TP6": {"canonical": "TP6_canonical", "alt": "TP6_alt"}, "THAT": {"canonical": "T_canonical", "alt": "T_alt"},
       "G018t": {"canonical": "G018t", "alt": "G018t"}, "BL": {"canonical": "H2_canonical", "alt": "H2_alt"},
       "COMP": {"canonical": "COMP", "alt": "COMP"}}
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


# ---------------------------------------------------------------- the one replaced conditioning function (distance window only)
def cut_ok_shell(o, star):
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] >= LO) & (o["dist"] < HI) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = SR.B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                            star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


SR.cut_ok = cut_ok_shell
_sk_boost = SK.boost_add


def boost_add(h, c, pool, oi, cu, cx):
    if h == "UTWa":
        return SK.BASE_SCALE * SK.gamma_template("TP6_canonical", c, pool, oi), None
    if h == "UTWb":
        return np.full(len(c["sep_kAU"]), SK.BASE_SCALE), None
    return _sk_boost(h, c, pool, oi, cu, cx)


SR.boost_add = boost_add


# ---------------------------------------------------------------- statistics
def wpool(d, s, idx):
    d, s = np.asarray(d, float)[idx], np.asarray(s, float)[idx]
    ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    return float(np.sum(d[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def pools(D, sig):
    c, m, f = wpool(D, sig, CLOSE), wpool(D, sig, MID), wpool(D, sig, FAR)
    return dict(close=c, mid=m, far=f, rise=(m[0] - c[0], math.hypot(m[1], c[1])))


def gls(y, X, C):
    Ci = np.linalg.inv(C)
    if X is None or X.shape[1] == 0:
        return float(y @ Ci @ y), np.array([]), np.zeros((0, 0))
    F = X.T @ Ci @ X
    Cov = np.linalg.inv(F)
    p = Cov @ X.T @ Ci @ y
    r = y - X @ p
    return float(r @ Ci @ r), p, Cov


def fit_one(D, S, Sc, C, form, afree):
    """form 'i': b + A S; 'iii': b + c S_COMP + A S.  afree False -> A = 1 (S None -> N).  Returns chi2, params, errors."""
    y = D.copy()
    cols = [np.ones(len(D))]
    if form == "iii":
        cols.append(Sc)
    if S is not None:
        if afree:
            cols.append(S)
        else:
            y = y - S
    X = np.array(cols).T
    c2, p, Cov = gls(y, X, C)
    return c2, p, np.sqrt(np.diag(Cov)), Cov


def fit_joint(Ds, Ss, Cs, afree):
    """one A shared, one flat offset per sample, block-diagonal covariance."""
    n = [len(d) for d in Ds]
    y = np.concatenate(Ds)
    C = np.zeros((sum(n), sum(n)))
    C[:n[0], :n[0]] = Cs[0]; C[n[0]:, n[0]:] = Cs[1]
    cols = [np.r_[np.ones(n[0]), np.zeros(n[1])], np.r_[np.zeros(n[0]), np.ones(n[1])]]
    if Ss is not None:
        S = np.concatenate(Ss)
        if afree:
            cols.append(S)
        else:
            y = y - S
    c2, p, Cov = gls(y, np.array(cols).T, C)
    return c2, p, np.sqrt(np.diag(Cov))


def w1(p, dchi):
    if p >= 0.05:
        if dchi is None:
            return "AT THE DATA"
        return "AT THE DATA, AHEAD OF NO RISE" if dchi <= -4 else ("AT THE DATA, BEHIND NO RISE" if dchi >= 4 else "AT THE DATA, LEVEL WITH NO RISE")
    return "STRAINED" if p >= 0.003 else "FAR FROM THE DATA"


def w2(A, sA):
    z0, z1 = A / sA, (A - 1) / sA
    w = "RISE SEEN AT THIS SHAPE" if z0 >= 3 else ("NO RISE SEEN AT THIS SHAPE" if z0 < 2 else "UNDECIDED")
    q = "SIZE AS PREDICTED" if abs(z1) < 2 else ("SIZE BELOW PREDICTION" if z1 <= -2 else "SIZE ABOVE PREDICTION")
    return f"{w}, {q}"


def w3(sA):
    return "SEPARABLE FROM COMPANIONS" if sA <= 1 / 3 else ("PARTLY SEPARABLE" if sA <= 0.5 else "NOT SEPARABLE FROM COMPANIONS")


def rise_word(rho, s, rho_tp6):
    if rho >= 3 * s:
        return "RISE PRESENT"
    if abs(rho) < 2 * s and abs(rho - rho_tp6) >= 2 * s:
        return "NO RISE"
    return "UNDECIDED"


def comb(xs):
    w = np.array([1 / s ** 2 for _, s in xs]); v = np.array([x for x, _ in xs])
    xc = float(np.sum(w * v) / np.sum(w)); sc = float(1 / math.sqrt(np.sum(w)))
    c2 = float(np.sum((v - xc) ** 2 * w))
    z = (xs[0][0] - xs[1][0]) / math.hypot(xs[0][1], xs[1][1])
    return dict(value=xc, sigma=sc, chi2=c2, p=float(CHI2.sf(c2, 1)), z_V_minus_U=-z, w=(w / w.sum()).tolist())


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); a_ = ap.parse_args()
    scr = a_.scr
    t0 = time.time()
    lines, RES = [], {"criteria_commit": "1423a414a5"}
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("DR4UX1: rise of r_b with separation, shell V, 250 pc U and combined (POST HOC, information only). " + HDR)
    catV = os.path.join(scr, "ux1_sample_V.csv")
    rows = list(csv.DictReader(open(catV)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    assert np.all((c["d_pc"] >= LO) & (c["d_pc"] < HI)), "a pair outside 250-500 pc in sample V"
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    th_cat, ruwe_max = fcol("theta_arcsec"), fcol("ruwe_max")
    _, vt_d, _ = wbp.ingest_csv(catV)
    s_d = c["sep_kAU"]
    P(f"  sample V: {n:,d} pairs (250 <= d < 500 pc asserted), sha256 {H.sha256(catV)[:16]}")
    RES["sample_V"] = dict(n=n, sha256=H.sha256(catV))
    GL = SR.GL
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])])
    GL["modmed_I"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_I[:-1], SR.EDGES_I[1:])])
    subsets = {"all": np.ones(n, bool), "clean": ruwe_max <= SR.RUWE_EDGES[0], "top": ruwe_max > SR.RUWE_EDGES[1], "th4": th_cat >= 4.0}
    GL["subsets"] = subsets
    # ---- measured (DP8 sepbins_data, boot 100 seed 5)
    rr = dp8.sepbins_data(s_d, vt_d, skX, vtX, edges=SR.EDGES_W)
    rb, sb = np.array([x["ratio"] for x in rr]), np.array([x["sig_med"] for x in rr])
    cnt = np.array([int(np.sum((s_d >= lo) & (s_d < hi) & (vt_d < wbp.VTCAP))) for lo, hi in zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])])
    k5 = np.array_equal(rb, SR.rb_fast(s_d, vt_d, np.ones(n, bool), GL["modmed_W"], SR.EDGES_W))
    P(f"  K5 fast r_b equals sepbins_data's ratio on V: {k5}")
    meas_sub = {sn: SR.rb_fast(s_d, vt_d, m, GL["modmed_W"], SR.EDGES_W) for sn, m in subsets.items()}
    # ---- joint bootstrap
    bp = os.path.join(scr, "ux1_boot.npz")
    if os.path.exists(bp):
        boot = dict(np.load(bp))
    else:
        rngb = np.random.default_rng(SEED_BOOT); boot = {}
        for sn, m in subsets.items():
            idx = np.flatnonzero(m)
            Bm = np.empty((N_BOOT, len(SR.EDGES_W) - 1))
            for k in range(N_BOOT):
                j = idx[rngb.integers(0, len(idx), len(idx))]
                Bm[k] = SR.rb_fast(s_d[j], vt_d[j], np.ones(len(j), bool), GL["modmed_W"], SR.EDGES_W)
            boot[sn] = Bm
        np.savez(bp, **boot)
    # ---- stars for the mocks (shell side root)
    Sz = np.load(os.path.join(SEXT, "stage_A.npz"))
    sid = Sz["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(SEXT, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    cols_need = ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec", "radial_velocity")
    kk = {t: o_[np.searchsorted(sid[o_], x)] for t, x in (("1", sid1), ("2", sid2))}
    for t, x in (("1", sid1), ("2", sid2)):
        assert np.all(sid[kk[t]] == x)
    for f in cols_need:
        col = Sz[f]
        for t in ("1", "2"):
            star[f + t] = np.asarray(col[kk[t]], float)
        del col
    for t, x in (("1", sid1), ("2", sid2)):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
        RES[f"n_corr_missing{t}"] = int((~have).sum())
    del sid, o_
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    P(f"  stars without a correlation row (0 used): {RES['n_corr_missing1']} / {RES['n_corr_missing2']}; pairs with an RV {has_rv.sum():,d} of {n:,d}")
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    for f in FOOTS:
        CM.a5()["solver_m1"](f)
    vi = lambda h: HYPS.index(h) if h in HYPS else 50 + ["UTWa", "UTWb"].index(h)

    def skies(name, hyps, seeds, tag):
        p = os.path.join(scr, name)
        if os.path.exists(p):
            z = np.load(p); d = {}
            for k in z.files:
                sn, h = k.split("|"); d.setdefault(sn, {})[h] = z[k]
            return d
        t1 = time.time()
        d = SK.run_skies(hyps, seeds, tag, vi)
        np.savez(p, **{f"{sn}|{h}": v for sn, dd in d.items() for h, v in dd.items()})
        P(f"  {name}: {len(seeds)} skies x {len(hyps)} ({time.time() - t1:.0f} s)")
        return d

    M = skies("ux1_main.npz", HYPS, [SEED_MAIN + k for k in range(R_MAIN)], 77)
    CAL = skies("ux1_cal.npz", HYPS, [SEED_CAL + k for k in range(N_CAL)], 78)
    TW = skies("ux1_twins.npz", ["UTWa", "UTWb", "COMP"], [SEED_TW + k for k in range(N_TW)], 79)
    # ---- V: Delta, sigma, pools, covariance, shapes
    Ma = M["all"]
    Nm = np.nanmean(Ma["H0"], 0); Nsd = np.nanstd(Ma["H0"], 0, ddof=1)
    DV = rb - Nm
    sV = np.sqrt(sb ** 2 + Nsd ** 2 / R_MAIN)
    shV = {h: np.nanmean(Ma[h] - Ma["H0"], 0) for h in HYPS}
    Cboot = np.cov(boot["all"][:, FB].T)
    CN = np.cov(Ma["H0"][:, FB].T) / R_MAIN
    CV = {"H0": Cboot + CN}
    for h in HYPS[1:]:
        CV[h] = Cboot + CN + np.cov((Ma[h] - Ma["H0"])[:, FB].T) / R_MAIN
    PV = pools(DV, sV)
    # ---- U from DR4SX1 / DR4SR1
    sx = json.load(open(os.path.join(SX1, "sx1_results.json")))
    sr = json.load(open(os.path.join(SR1, "sr1_results.json")))
    DU = np.array(sx["words_data"]["Delta"], float); sU = np.array(sx["words_data"]["sigma"], float)
    PU = pools(DU, sU)
    assert abs(PU["close"][0] - sx["words_data"]["close"][0]) < 1e-12 and abs(PU["mid"][0] - sx["words_data"]["mid"][0]) < 1e-12
    tU = sr["table"]
    DU12 = np.array(tU["Delta"], float)[FB]
    shU = {h: np.array(v, float) for h, v in tU["shapes"].items()}
    CU = {h: np.array(v, float) for h, v in tU["C"].items()}
    # ---- the TP6-size rise per sample and footing (data weights)
    def tp_rise(sh, sig):
        return wpool(sh, sig, MID)[0] - wpool(sh, sig, CLOSE)[0]
    RISE = {}
    for f in FOOTS:
        h = TPL["TP6"][f]
        rtV, rtU = tp_rise(shV[h], sV), tp_rise(shU[h], sU)
        cb = comb([PU["rise"], PV["rise"]])
        rt_c = cb["w"][0] * rtU + cb["w"][1] * rtV
        RISE[f] = dict(tp6_rise_V=rtV, tp6_rise_U=rtU, tp6_rise_comb=rt_c, comb=cb,
                       word_V=rise_word(PV["rise"][0], PV["rise"][1], rtV), word_U=rise_word(PU["rise"][0], PU["rise"][1], rtU),
                       that_rise_V=tp_rise(shV[TPL["THAT"][f]], sV), that_rise_U=tp_rise(shU[TPL["THAT"][f]], sU),
                       bl_rise_V=tp_rise(shV[TPL["BL"][f]], sV), bl_rise_U=tp_rise(shU[TPL["BL"][f]], sU))
        RISE[f]["word"] = ("SAMPLES DISAGREE" if abs(cb["z_V_minus_U"]) > 2.5 else rise_word(cb["value"], cb["sigma"], rt_c))
    RISE["comp_rise_V"] = tp_rise(shV["COMP"], sV); RISE["comp_rise_U"] = tp_rise(shU["COMP"], sU)
    RISE["g018t_rise_V"] = tp_rise(shV["G018t"], sV); RISE["g018t_rise_U"] = tp_rise(shU["G018t"], sU)
    POOLC = {k: comb([PU[k], PV[k]]) for k in ("close", "mid", "far", "rise")}
    # ---- template fits on V (form i, iii) with calibration
    DV12 = DV[FB]
    calD = {h: CAL["all"][h][:, FB] - Nm[FB] for h in HYPS}

    def fitset(D, sh, C, Sc_key="COMP"):
        out = {}
        c2N, pN, eN, _ = fit_one(D, None, None, C["H0"], "i", False)
        out["N"] = dict(chi2=c2N, b=float(pN[0]), sb=float(eN[0]))
        c2Ni, pNi, eNi, _ = fit_one(D, None, sh[Sc_key][FB], C["COMP"], "iii", False)
        out["N_iii"] = dict(chi2=c2Ni, b=float(pNi[0]), c=float(pNi[1]), sc=float(eNi[1]))
        for f in FOOTS:
            for k in ("TP6", "THAT", "G018t", "BL", "COMP"):
                h = TPL[k][f]
                S = sh[h][FB]
                c2f, pf, ef, _ = fit_one(D, S, None, C[h], "i", False)
                c2a, pa, ea, _ = fit_one(D, S, None, C[h], "i", True)
                r = dict(chi2_fixed=c2f, b_fixed=float(pf[0]), chi2_free=c2a, A=float(pa[1]), sA=float(ea[1]), b_free=float(pa[0]))
                if k != "COMP":
                    c3, p3, e3, Cov3 = fit_one(D, S, sh["COMP"][FB], C[h], "iii", True)
                    r.update(A_iii=float(p3[2]), sA_iii=float(e3[2]), c_iii=float(p3[1]),
                             corr_iii=float(Cov3[1, 2] / math.sqrt(Cov3[1, 1] * Cov3[2, 2])))
                out[f"{k}|{f}"] = r
        return out

    FV = fitset(DV12, shV, CV)
    # calibrated p on V: planted skies of each template fitted with the data covariance
    def pcal_V(key, f):
        if key == "N":
            ch = np.array([fit_one(x, None, None, CV["H0"], "i", False)[0] for x in calD["H0"]])
            return float(np.mean(ch >= FV["N"]["chi2"])), ch
        h = TPL[key][f]
        ch = np.array([fit_one(x, shV[h][FB], None, CV[h], "i", False)[0] for x in calD[h]])
        return float(np.mean(ch >= FV[f"{key}|{f}"]["chi2_fixed"])), ch
    pN_V, chN_V = pcal_V("N", None)
    WV = {"N": w1(pN_V, None), "N_pcal": pN_V, "N_pasym": float(CHI2.sf(FV["N"]["chi2"], 11))}
    for f in FOOTS:
        for k in ("TP6", "THAT", "G018t", "BL", "COMP"):
            r = FV[f"{k}|{f}"]
            p, _ = pcal_V(k, f)
            dch = r["chi2_fixed"] - FV["N"]["chi2"]
            WV[f"{k}|{f}"] = dict(p_cal=p, p_asym=float(CHI2.sf(r["chi2_fixed"], 11)), dchi2=dch, W1=w1(p, dch), W2=w2(r["A"], r["sA"]),
                                  W3=(w3(r["sA_iii"]) if k != "COMP" else "n/a"))
    # ---- joint fit U + V (shared A, per-sample offsets); calibrated with sky k of U's DR4SR1 calibration and sky k of V's
    calU = {}
    for ch_ in range(2):
        z = np.load(os.path.join(SR1SCR, f"sr1_cal_{ch_}.npz"))
        for h in set(TPL[k][f] for k in TPL for f in FOOTS) | {"H0"}:
            calU.setdefault(h, []).append(z[f"all|{h}"])
    NmU = np.array(tU["Nmean"], float)
    calU = {h: np.concatenate(v)[:, FB] - NmU[FB] for h, v in calU.items()}
    J = {}
    c2NJ, pNJ, _ = fit_joint([DU12, DV12], None, [CU["H0"], CV["H0"]], False)
    chNJ = np.array([fit_joint([calU["H0"][k], calD["H0"][k]], None, [CU["H0"], CV["H0"]], False)[0] for k in range(N_CAL)])
    J["N"] = dict(chi2=c2NJ, b_U=float(pNJ[0]), b_V=float(pNJ[1]), p_cal=float(np.mean(chNJ >= c2NJ)), p_asym=float(CHI2.sf(c2NJ, 22)))
    J["N"]["W1"] = w1(J["N"]["p_cal"], None)
    for f in FOOTS:
        for k in ("TP6", "THAT", "G018t", "BL", "COMP"):
            h = TPL[k][f]
            Ss, Cs = [shU[h][FB], shV[h][FB]], [CU[h], CV[h]]
            c2f, pf, _ = fit_joint([DU12, DV12], Ss, Cs, False)
            c2a, pa, ea = fit_joint([DU12, DV12], Ss, Cs, True)
            chk = np.array([fit_joint([calU[h][q], calD[h][q]], Ss, Cs, False)[0] for q in range(N_CAL)])
            p = float(np.mean(chk >= c2f)); dch = c2f - c2NJ
            r = dict(chi2_fixed=c2f, p_cal=p, p_asym=float(CHI2.sf(c2f, 22)), dchi2=dch, A=float(pa[2]), sA=float(ea[2]),
                     b_U=float(pa[0]), b_V=float(pa[1]), W1=w1(p, dch), W2=w2(float(pa[2]), float(ea[2])))
            if k != "COMP":   # joint form iii: offsets and COMP amplitude per sample... one shared c (same template)
                n0 = 12
                y = np.concatenate([DU12, DV12])
                Cb = np.zeros((24, 24)); Cb[:n0, :n0] = Cs[0]; Cb[n0:, n0:] = Cs[1]
                X = np.array([np.r_[np.ones(12), np.zeros(12)], np.r_[np.zeros(12), np.ones(12)],
                              np.r_[shU["COMP"][FB], shV["COMP"][FB]], np.r_[Ss[0], Ss[1]]]).T
                c3, p3, Cov3 = gls(y, X, Cb)
                e3 = np.sqrt(np.diag(Cov3))
                r.update(A_iii=float(p3[3]), sA_iii=float(e3[3]), c_iii=float(p3[2]), corr_iii=float(Cov3[2, 3] / math.sqrt(Cov3[2, 2] * Cov3[3, 3])),
                         W3=w3(float(e3[3])))
            J[f"{k}|{f}"] = r
    # joint N under (iii)
    y = np.concatenate([DU12, DV12]); Cb = np.zeros((24, 24)); Cb[:12, :12] = CU["COMP"]; Cb[12:, 12:] = CV["COMP"]
    X = np.array([np.r_[np.ones(12), np.zeros(12)], np.r_[np.zeros(12), np.ones(12)], np.r_[shU["COMP"][FB], shV["COMP"][FB]]]).T
    c3, p3, Cov3 = gls(y, X, Cb)
    J["N_iii"] = dict(chi2=c3, b_U=float(p3[0]), b_V=float(p3[1]), c=float(p3[2]), sc=float(math.sqrt(Cov3[2, 2])))
    # ---- twins on mock shells
    Tw = TW["all"]
    twr = {}
    for h in ("UTWa", "UTWb", "COMP"):
        Dk = Tw[h] - Nm
        rises, words_, A_, sA_ = [], [], [], []
        for x in Dk:
            pp = pools(x, sV)
            rises.append(pp["rise"][0])
            words_.append(rise_word(pp["rise"][0], pp["rise"][1], RISE["canonical"]["tp6_rise_V"]))
            _, pa, ea, _ = fit_one(x[FB], shV["TP6_canonical"][FB], None, CV["TP6_canonical"], "i", True)
            A_.append(float(pa[1])); sA_.append(float(ea[1]))
        twr[h] = dict(rise=rises, word=words_, A_TP6=A_, sA_TP6=sA_)
    srise = PV["rise"][1]
    rt_a = SK.BASE_SCALE * RISE["canonical"]["tp6_rise_V"]
    a = twr["UTWa"]
    twa_rise = sum(abs(r - rt_a) < 2 * srise for r in a["rise"])
    twa_A = sum(abs(x - 1) < 2 * s for x, s in zip(a["A_TP6"], a["sA_TP6"]))
    TWa_pass = twa_rise >= 16 and abs(np.mean(a["A_TP6"]) - 1) < 0.25 and twa_A >= 16
    b_ = twr["UTWb"]
    twb_np = sum(w != "RISE PRESENT" for w in b_["word"])
    TWb_pass = twb_np >= 18 and abs(np.mean(b_["rise"])) < 0.5 * srise
    cc = twr["COMP"]
    twc_rp = sum(w == "RISE PRESENT" for w in cc["word"]); twc_2s = sum(r >= 2 * srise for r in cc["rise"])
    twc_tp6 = sum(x / s >= 2 for x, s in zip(cc["A_TP6"], cc["sA_TP6"]))
    TWc_bite = twc_2s >= 10
    # TWd: TWb skies with the 5-7 kAU bin raised by 5 sqrt(C_bb); N p_cal under (i)
    j57 = 7
    twd = []
    for x in Tw["UTWb"]:
        y = (x - Nm)[FB].copy(); y[j57] += 5 * math.sqrt(CV["H0"][j57, j57])
        c2 = fit_one(y, None, None, CV["H0"], "i", False)[0]
        twd.append(float(np.mean(chN_V >= c2)))
    TWd_pass = sum(p < 0.01 for p in twd) >= 18
    RES["twins"] = dict(TWa=dict(pass_=bool(TWa_pass), n_rise_within_2s=twa_rise, mean_A=float(np.mean(a["A_TP6"])), n_A_within_2s=twa_A,
                                 predicted_rise=rt_a, mean_rise=float(np.mean(a["rise"]))),
                        TWb=dict(pass_=bool(TWb_pass), n_not_rise_present=twb_np, n_no_rise=sum(w == "NO RISE" for w in b_["word"]),
                                 mean_rise=float(np.mean(b_["rise"])), mean_A=float(np.mean(b_["A_TP6"]))),
                        TWc=dict(bite=bool(TWc_bite), n_rise_present=twc_rp, n_rise_ge_2s=twc_2s, n_TP6_z0_ge2=twc_tp6, mean_rise=float(np.mean(cc["rise"])),
                                 predicted_rise=RISE["comp_rise_V"], mean_A_TP6=float(np.mean(cc["A_TP6"]))),
                        TWd=dict(pass_=bool(TWd_pass), n_p_lt_001=sum(p < 0.01 for p in twd)), raw=twr)
    rise_ok, w1_ok = TWa_pass and TWb_pass, TWd_pass
    FINAL = {}
    for f in FOOTS:
        wd = RISE[f]["word"]
        FINAL[f] = wd if rise_ok else f"NO WORD (twin failed); the rule alone gives {wd}"
    # ---- information: subsets (close / mid pools)
    info = {}
    for sn in ("clean", "top", "th4"):
        Dsn = meas_sub[sn] - np.nanmean(M[sn]["H0"], 0)
        ssn = np.sqrt(np.nanstd(boot[sn], 0, ddof=1) ** 2 + np.nanstd(M[sn]["H0"], 0, ddof=1) ** 2 / R_MAIN)
        info[sn] = pools(Dsn, ssn)
    RES.update(K5=bool(k5), measured=dict(rb=rb.tolist(), sig=sb.tolist(), n=cnt.tolist()), Newton=dict(mean=Nm.tolist(), sd=Nsd.tolist()),
               modmed_W=GL["modmed_W"].tolist(), Delta_V=DV.tolist(), sigma_V=sV.tolist(), shapes_V={h: v.tolist() for h, v in shV.items()},
               pools_V=PV, pools_U=PU, pools_comb=POOLC, rise=RISE, fits_V=FV, words_V=WV, joint=J, final_rise_words=FINAL,
               twins_ok=dict(rise=bool(rise_ok), W1=bool(w1_ok), W3=bool(TWc_bite)), info_subsets=info,
               Cboot_V=Cboot.tolist())
    # ---- print
    P("")
    for f in FOOTS:
        P(f"RISE WORD ({f}, combined U + V): {FINAL[f]}")
    P("")
    P("Per bin, sample V (shell 250-500 pc): n | r_b +- err | Newton | Delta (sigma) | TP6 can | THAT can | G018t | BL can | COMP")
    for j, (lo, hi) in enumerate(zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])):
        P(f"  {lo:6.2f}-{hi:6.2f} | {cnt[j]:5d} | {rb[j]:+.4f} +- {sb[j]:.4f} | {Nm[j]:+.4f} | {DV[j]:+.4f} ({DV[j] / sV[j]:+5.2f}) | "
          f"{shV['TP6_canonical'][j]:+.4f} | {shV['T_canonical'][j]:+.4f} | {shV['G018t'][j]:+.4f} | {shV['H2_canonical'][j]:+.4f} | {shV['COMP'][j]:+.4f}")
    P("")
    P("Pools (Delta = measured - Newton):     U (250 pc)          V (250-500 pc)      combined            chi2 (1 dof)  z(V-U)")
    for k in ("close", "mid", "far", "rise"):
        cb = POOLC[k]
        P(f"  {k:5s}  {PU[k][0]:+.4f} +- {PU[k][1]:.4f}   {PV[k][0]:+.4f} +- {PV[k][1]:.4f}   {cb['value']:+.4f} +- {cb['sigma']:.4f}   "
          f"{cb['chi2']:6.2f} (p {cb['p']:.3f})  {cb['z_V_minus_U']:+.2f}")
    for f in FOOTS:
        x = RISE[f]
        P(f"  {f}: TP6-size rise U {x['tp6_rise_U']:+.4f}, V {x['tp6_rise_V']:+.4f}, combined {x['tp6_rise_comb']:+.4f}; THAT-size U {x['that_rise_U']:+.4f} "
          f"V {x['that_rise_V']:+.4f}; bare law U {x['bl_rise_U']:+.4f} V {x['bl_rise_V']:+.4f}; words alone: U {x['word_U']}, V {x['word_V']}")
    P(f"  COMP-size rise U {RISE['comp_rise_U']:+.4f} V {RISE['comp_rise_V']:+.4f}; G018t-size rise U {RISE['g018t_rise_U']:+.4f} V {RISE['g018t_rise_V']:+.4f}")
    P("")
    P(f"Template fits, form (i) on 12 bins 0.3-30 kAU. V alone: N chi2 {FV['N']['chi2']:.2f} (p_cal {pN_V:.2f}, p_asym {WV['N_pasym']:.2f}), "
      f"offset {FV['N']['b']:+.4f} -> {WV['N']}; N under (iii): b {FV['N_iii']['b']:+.4f}, c {FV['N_iii']['c']:.2f} +- {FV['N_iii']['sc']:.2f}")
    P(f"  joint U+V: N chi2 {J['N']['chi2']:.2f} / 22 dof (p_cal {J['N']['p_cal']:.2f}, p_asym {J['N']['p_asym']:.2f}), offsets U {J['N']['b_U']:+.4f} V {J['N']['b_V']:+.4f} -> {J['N']['W1']}; "
      f"N (iii): c {J['N_iii']['c']:.2f} +- {J['N_iii']['sc']:.2f}")
    for f in FOOTS:
        for k in ("TP6", "THAT", "G018t", "BL", "COMP"):
            r, w = FV[f"{k}|{f}"], WV[f"{k}|{f}"]
            jr = J[f"{k}|{f}"]
            s3 = f"; (iii) A {r['A_iii']:.2f} +- {r['sA_iii']:.2f} corr {r['corr_iii']:+.2f}" if k != "COMP" else ""
            j3 = f"; (iii) A {jr['A_iii']:.2f} +- {jr['sA_iii']:.2f} corr {jr['corr_iii']:+.2f} {jr['W3']}" if k != "COMP" else ""
            P(f"  {k:5s} {f:9s} V: chi2(A=1) {r['chi2_fixed']:6.2f} p_cal {w['p_cal']:.2f} dchi2 {w['dchi2']:+6.2f} | A {r['A']:+.2f} +- {r['sA']:.2f}{s3} | "
              f"{w['W1']}; {w['W2']}; {w['W3']}")
            P(f"  {'':5s} {'':9s} joint: chi2(A=1) {jr['chi2_fixed']:6.2f} p_cal {jr['p_cal']:.2f} dchi2 {jr['dchi2']:+6.2f} | A {jr['A']:+.2f} +- {jr['sA']:.2f}{j3} | "
              f"{jr['W1']}; {jr['W2']}")
    P("")
    t = RES["twins"]
    P(f"Twins (20 mock shells each): TWa planted TP6 x 1.038: rise within 2 sigma of {t['TWa']['predicted_rise']:+.4f} in {t['TWa']['n_rise_within_2s']}/20 "
      f"(mean {t['TWa']['mean_rise']:+.4f}), mean A {t['TWa']['mean_A']:.2f}, |A-1|<2sA in {t['TWa']['n_A_within_2s']}/20 -> {'PASS' if TWa_pass else 'FAIL'}")
    P(f"  TWb Newton x 1.038: not RISE PRESENT in {t['TWb']['n_not_rise_present']}/20 (NO RISE in {t['TWb']['n_no_rise']}), mean rise {t['TWb']['mean_rise']:+.4f} "
      f"-> {'PASS' if TWb_pass else 'FAIL'}")
    P(f"  TWc COMP: rise >= 2 sigma in {twc_2s}/20 (bite {'yes' if TWc_bite else 'NO: no power'}), RISE PRESENT in {twc_rp}/20, TP6 A >= 2 sigma in "
      f"{twc_tp6}/20; mean rise {t['TWc']['mean_rise']:+.4f} (COMP shape {RISE['comp_rise_V']:+.4f})")
    P(f"  TWd 5-7 kAU bin + 5 sigma: N p_cal < 0.01 in {t['TWd']['n_p_lt_001']}/20 -> {'PASS' if TWd_pass else 'FAIL'}")
    P("")
    P("Information (V, no words): " + "; ".join(f"{sn}: close {info[sn]['close'][0]:+.4f} +- {info[sn]['close'][1]:.4f}, mid {info[sn]['mid'][0]:+.4f} +- "
                                                f"{info[sn]['mid'][1]:.4f}, rise {info[sn]['rise'][0]:+.4f} +- {info[sn]['rise'][1]:.4f}" for sn in info))
    RES["wall_s"] = time.time() - t0
    P(f"wall {time.time() - t0:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "ux1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "ux1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
