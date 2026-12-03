#!/usr/bin/env python3
"""DR4TS1 step 2: forward count model for a third shell (500 pc to D_out) and the synthetic third-shell samples for the power runs.

Templates = sample V (DR4UX1, 27,418 pairs at 250-500 pc; published and unsealed; every template asserted d < 500 pc).  Each
template pair keeps its absolute magnitudes, masses, separation, sky direction, error scale (its own errors relative to the DR4
median error at its G) and is moved along its line of sight.  Its pass probability at distance d is
    P_i(d) = rho(z) x [G < 17 both] x [plx S/N >= 40 both] x P(cut 5) x C(theta = s / d)
with rho(z) the fitted vertical profile, the DR4 median error-vs-G relation, cut 5 = |d1 - d2| < min(4 sd, 8 pc) for Gaussian
parallax errors as stated, and C(theta) the empirical angular completeness of pairs passing the non-velocity cuts (ts1_counts).
1/Vmax: a template stands for 1 / sum_V d^2 P_i(d) of space density, so the expected count in a window T is
    N_T = sum_i [sum_T d^2 P_i(d)] / [sum_V d^2 P_i(d)].
Checks: (a) the 500-560 pc slab predicted against the real slab count (non-velocity count x V's velocity-cut fraction);
(b) V's near half (250-375) predicting its far half (375-500).  The T predictions are then scaled per band by the slab ratio
(PROVISIONAL).  The registered gamma-hat sample needs the vtilde-error cut (cut 15), modelled from each template's proper-motion
errors (sigma_vt = 4.74 d sigma_dmu / v_c <= 0.1 max(1, vt / 2), vt the template's own published vtilde).
Synthetic third-shell samples (Poisson copies of the templates at drawn distances) are written to the scratch dir for ts1_skies.py.
No star at d >= 500 pc is read here; no velocity of any pair beyond 500 pc exists or is formed.
  TS1_CAT_V=<ux1_sample_V.csv> TS1_SCR=<scratch> caffeinate -i nice -n 10 python3 -I -B ts1_model.py
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CP1_clean_pairs_rise_test"))
import cp1_common as K  # noqa: E402  (read-only: load_nonvel, cells_of, clean_mask; its imports install the socket guard)
sys.path.pop(0)
wbp, SR = K.wbp, K.SR
K.CAT["V"] = os.environ["TS1_CAT_V"]
SCR = os.environ["TS1_SCR"]
os.makedirs(SCR, exist_ok=True)
CNT = json.load(open(os.path.join(HERE, "ts1_counts.json")))
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0]
NB = len(EDGES) - 1
CLOSE, MID, FAR = list(range(0, 5)), list(range(5, 12)), list(range(12, 15))
DG = np.arange(250.0, 1000.01, 2.0)
DDG = 2.0
SEED_SYN = 20261303000
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def gmed_fn():
    em = CNT["error_medians"]
    gc = 0.5 * (np.array(em["G_edges"][:-1]) + np.array(em["G_edges"][1:]))
    out = {}
    for k in ("parallax_error", "pmra_error", "pmdec_error"):
        y = np.array(em[k], float); ok = np.isfinite(y)
        out[k] = (lambda gg, x=gc[ok], yy=y[ok]: np.interp(gg, x, yy))
    return out


def C_theta(theta, t50, w):
    return 1.0 / (1.0 + np.exp(-(np.log(np.maximum(theta, 1e-6)) - math.log(t50)) / w))


def main():
    t0 = time.time()
    P("DR4TS1 forward count model and synthetic third-shell samples (templates: sample V, 250-500 pc). " + HDR)
    c, star, ex = K.load_nonvel("V")
    n = ex["n"]
    assert np.all(c["d_pc"] < 500.0) and np.all(c["d_pc"] >= 250.0), "a template outside 250-500 pc"
    _, vt_V, _ = wbp.ingest_csv(K.CAT["V"])            # sample V is published and unsealed (DR4UX1); used only for cut 15's vt / 2 term
    cz = np.load(os.path.join(K.EXTS["V"], "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    for t, x in (("1", ex["sid1"]), ("2", ex["sid2"])):
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del cz, cs_, co
    gm = gmed_fn()
    Ct = CNT["C_theta"]; t50, wC = Ct["t50"], Ct["w"]
    dp = CNT["density_profile"]
    s_au = c["sep_kAU"] * 1e3
    d0 = c["d_pc"]
    sinb = np.sin(np.radians(c["b_gal"]))
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    E1, E2 = star["parallax_error1"], star["parallax_error2"]
    q1 = E1 / gm["parallax_error"](G1); q2 = E2 / gm["parallax_error"](G2)       # each star's error scale (scan law etc.)
    Mt = c["M1_msun"] + c["M2_msun"]
    vc = np.sqrt(wbp.G * Mt * wbp.MSUN / (s_au * wbp.AU)) / 1e3
    spm1 = np.sqrt(0.5 * (star["pmra_error1"] ** 2 + star["pmdec_error1"] ** 2)) / gm["pmra_error"](G1)
    spm2 = np.sqrt(0.5 * (star["pmra_error2"] ** 2 + star["pmdec_error2"] ** 2)) / gm["pmra_error"](G2)
    RES = {"n_templates": n}

    def pass_grid(profile="single", ftrue=1.0, cmodel="fit"):
        """P_i(d) on the grid (n x len(DG), float32) and the cut-15 pass at each d (bool), never any velocity."""
        Pm = np.zeros((n, len(DG)), np.float32)
        P15 = np.zeros((n, len(DG)), bool)
        for k, d in enumerate(DG):
            dm = 5 * np.log10(d / d0)
            g1, g2 = G1 + dm, G2 + dm
            e1, e2 = q1 * gm["parallax_error"](g1), q2 * gm["parallax_error"](g2)
            p = 1000.0 / d
            ok = (g1 < 17) & (g2 < 17) & (p / e1 >= 40) & (p / e2 >= 40)
            sd = d ** 2 * np.hypot(e1, e2) / 1000.0
            p5 = erf(np.minimum(4 * sd, 8.0) / (ftrue * sd * math.sqrt(2)))
            th = s_au / d
            if cmodel == "fit":
                cc = C_theta(th, t50, wC)
            elif cmodel == "shift_hi":       # PROVISIONAL variant: completeness 30 % better in angle (t50 / 1.3)
                cc = C_theta(th, t50 / 1.3, wC)
            else:
                cc = np.ones(n)
            z = d * sinb + (dp["single_exp"]["z0_pc"] if profile == "single" else dp["thin_plus_thick"]["z0_pc"])
            if profile == "single":
                rho = np.exp(-np.abs(z) / dp["single_exp"]["h_pc"])
            else:
                rho = 0.88 * np.exp(-np.abs(z) / dp["thin_plus_thick"]["h_thin_pc"]) + 0.12 * np.exp(-np.abs(z) / 900.0)
            Pm[:, k] = (ok * p5 * cc * rho).astype(np.float32)
            sdmu = np.hypot(spm1 * gm["pmra_error"](g1), spm2 * gm["pmra_error"](g2))
            P15[:, k] = 4.74047 * sdmu * d / 1000.0 / vc <= 0.1 * np.maximum(1.0, vt_V / 2)
        return Pm, P15

    def window_weights(Pm, lo, hi):
        m = (DG >= lo) & (DG < hi)
        return (Pm[:, m] * DG[m] ** 2).sum(1) * DDG

    jb = np.searchsorted(EDGES, c["sep_kAU"], "right") - 1
    jb = np.where((c["sep_kAU"] >= 0.3) & (c["sep_kAU"] < 100), jb, -1)
    bands = {"close": np.isin(jb, CLOSE), "mid": np.isin(jb, MID), "far": np.isin(jb, FAR)}
    slab_real = CNT["slab_500_560"]["est_bands"]
    variants = [("main", "single", 1.0, "fit"), ("thin+thick", "thick", 1.0, "fit"), ("errors x1.073 (DR4NZ1)", "single", 1.073, "fit"),
                ("C(theta) 30 % better", "single", 1.0, "shift_hi")]
    WIN = [("500-560", 500, 560), ("500-700", 500, 700), ("500-1000", 500, 1000), ("700-1000", 700, 1000)]
    PRED = {}
    keep_main = None
    for vn, prof, ft, cm in variants:
        Pm, P15 = pass_grid(prof, ft, cm)
        WV = window_weights(Pm, 250, 500)
        okt = WV > 0
        out = {}
        for wn, lo, hi in WIN:
            lam = np.where(okt, window_weights(Pm, lo, hi) / np.where(okt, WV, 1), 0.0)
            out[wn] = {b: float(lam[m].sum()) for b, m in bands.items()}
            out[wn]["per_bin"] = [float(lam[jb == j].sum()) for j in range(NB)]
        # check (b): near half predicts far half
        WN = window_weights(Pm, 250, 375)
        okn = (WN > 0) & (d0 < 375)
        lamF = np.where(okn, window_weights(Pm, 375, 500) / np.where(okn, WN, 1), 0.0)
        far_obs = {b: int((m & (d0 >= 375)).sum()) for b, m in bands.items()}
        out["check_near_to_far"] = {b: dict(pred=float(lamF[m].sum()), obs=far_obs[b]) for b, m in bands.items()}
        out["slab_ratio_real_over_pred"] = {b: slab_real[b] / out["500-560"][b] for b in ("close", "mid", "far")}
        PRED[vn] = out
        if vn == "main":
            keep_main = (Pm, P15, WV)
        P(f"  variant {vn}:")
        P("    window     | close   | mid     | far    (raw model, V's velocity-cut fractions implicit in the templates)")
        for wn, _, _ in WIN:
            P(f"    {wn:10s} | {out[wn]['close']:7.0f} | {out[wn]['mid']:7.0f} | {out[wn]['far']:6.0f}")
        P(f"    check (a) slab 500-560: real/model close {out['slab_ratio_real_over_pred']['close']:.3f}, mid "
          f"{out['slab_ratio_real_over_pred']['mid']:.3f}, far {out['slab_ratio_real_over_pred']['far']:.3f}")
        P("    check (b) near half -> far half: " + ", ".join(f"{b} pred {v['pred']:.0f} / obs {v['obs']}" for b, v in out["check_near_to_far"].items()))
    RES["predictions"] = PRED
    # ------------------------------------------------------------ slab-calibrated counts (main variant), rise sample and registered sample
    Pm, P15, WV = keep_main
    okt = WV > 0
    cal = PRED["main"]["slab_ratio_real_over_pred"]
    Rch = CNT["R_chance_vs_d"]["linear"]
    # cut-15 model at the templates' own distances (V), calibrates the model's absolute level against the measured 0.887
    k0 = np.clip(np.searchsorted(DG, d0) - 1, 0, len(DG) - 1)
    f15_V = float(np.mean(P15[np.arange(n), k0][bands["mid"]]))
    RES["f15_V_model"] = f15_V
    TAB = {}
    for wn, lo, hi in WIN:
        m = (DG >= lo) & (DG < hi)
        lam = np.where(okt, (Pm[:, m] * DG[m] ** 2).sum(1) * DDG / np.where(okt, WV, 1), 0.0)
        lam15 = np.where(okt, ((Pm[:, m] * P15[:, m]) * DG[m] ** 2).sum(1) * DDG / np.where(okt, WV, 1), 0.0)
        row = {}
        for b, mm in bands.items():
            row[b] = float(lam[mm].sum() * cal[b])
        # registered sample (2-30 kAU): V's registered fraction 13,111 / 15,360 split into cut 15 (model) and the rest (NSS/A17, cut 13 cones)
        f15_T = float(lam15[bands["mid"]].sum() / max(lam[bands["mid"]].sum(), 1e-9))
        row["f_cut15_model"] = f15_T
        row["registered_R"] = row["mid"] * (13111.0 / 15360.0) * f15_T / f15_V
        TAB[wn] = row
    RES["calibrated_counts"] = TAB
    RES["slab_calibration"] = cal
    P("")
    P(f"  cut-15 model pass at V's own distances (2-30 kAU): {f15_V:.3f} (the registered chain measured 13,111 / 14,787 = 0.887 after A_V)")
    P("  SLAB-CALIBRATED COUNTS (rise sample = V's cuts; registered gamma-hat sample R adds cut 12/13/15 as V's fraction x cut-15 model ratio):")
    P("    window     | close 0.3-2 | mid 2-30 | far 30-100 | f_cut15 model | registered R (2-30)")
    for wn, row in TAB.items():
        P(f"    {wn:10s} | {row['close']:11.0f} | {row['mid']:8.0f} | {row['far']:10.0f} | {row['f_cut15_model']:13.3f} | {row['registered_R']:8.0f}")
    P(f"    reference: U (0-250) close 14,899 / mid 8,409 / registered 7,416; V (250-500) close 10,944 / mid 15,360 / registered 13,111")
    P(f"    R_chance trend (needed 2-30 kAU set): slope {Rch['slope_per_pc']:+.2e} per pc, i.e. no loss beyond V's; not applied (PROVISIONAL)")
    # mass and acceleration of the pairs that survive (information): lambda-weighted medians
    for wn, lo, hi in WIN[1:3]:
        m = (DG >= lo) & (DG < hi)
        lam = np.where(okt, (Pm[:, m] * DG[m] ** 2).sum(1) * DDG / np.where(okt, WV, 1), 0.0)
        o = np.argsort(Mt); cw = np.cumsum(lam[o]) / lam.sum()
        mmed = float(Mt[o][np.searchsorted(cw, 0.5)])
        RES.setdefault("median_Mtot", {})[wn] = mmed
        P(f"    {wn}: median total mass of the surviving pairs {mmed:.2f} Msun (V: {float(np.median(Mt)):.2f})")
    # ------------------------------------------------------------ synthetic third-shell samples for the power runs
    rng = np.random.default_rng(SEED_SYN)
    ruwe_m = float(np.nanmedian(np.concatenate([star["ruwe1"], star["ruwe2"]])))
    RES["ruwe_dilution_anchor"] = ruwe_m
    syn_info = {}
    for wn, lo, hi in (("500-700", 500, 700), ("500-1000", 500, 1000)):
        m = (DG >= lo) & (DG < hi)
        wgrid = Pm[:, m].astype(float) * DG[m] ** 2
        lam_raw = np.where(okt, wgrid.sum(1) * DDG / np.where(okt, WV, 1), 0.0)
        lam = lam_raw * np.select([bands["close"], bands["mid"], bands["far"]], [cal["close"], cal["mid"], cal["far"]], 0.0)
        ncopy = rng.poisson(lam)
        idx = np.repeat(np.arange(n), ncopy)
        cdf = np.cumsum(wgrid[idx], 1); cdf /= cdf[:, -1:]
        u = rng.random(len(idx))
        kd = np.array([np.searchsorted(cdf[i], u[i]) for i in range(len(idx))])
        dnew = DG[m][kd] + DDG * rng.random(len(idx))          # inside [grid point, grid point + 2 pc)
        dm = 5 * np.log10(dnew / d0[idx])
        cc = {k: v[idx].copy() for k, v in c.items()}
        cc["d_pc"] = dnew
        cc["R_chance"] = np.zeros(len(idx))
        st = {}
        for t in ("1", "2"):
            G_ = star["phot_g_mean_mag" + t][idx] + dm
            st["phot_g_mean_mag" + t] = G_
            st["parallax" + t] = 1000.0 / dnew
            st["parallax_error" + t] = (q1 if t == "1" else q2)[idx] * gm["parallax_error"](G_)
            for k in ("pmra_error", "pmdec_error"):
                st[k + t] = star[k + t][idx] / gm["pmra_error"](star["phot_g_mean_mag" + t][idx]) * gm["pmra_error"](G_)
            st["pmra_pmdec_corr" + t] = star["pmra_pmdec_corr" + t][idx]
            st["r_pa" + t] = star["r_pa" + t][idx]; st["r_pd" + t] = star["r_pd" + t][idx]
            # single-star motions of the V templates (published sample) scaled to the new distance, for the perspective term only
            st["pmra" + t] = star["pmra" + t][idx] * d0[idx] / dnew
            st["pmdec" + t] = star["pmdec" + t][idx] * d0[idx] / dnew
            rv = star["radial_velocity" + t][idx]
            st["radial_velocity" + t] = np.where(G_ < 16.0, rv, np.nan)     # PROVISIONAL: RVs kept only brighter than G 16
            # RUWE excess above the median diluted by (d0 / d) x (sigma(G0) / sigma(G)) (PROVISIONAL)
            r0 = star["ruwe" + t][idx]
            f = (d0[idx] / dnew) * gm["parallax_error"](star["phot_g_mean_mag" + t][idx]) / gm["parallax_error"](G_)
            st["ruwe" + t] = np.where(r0 > ruwe_m, ruwe_m + (r0 - ruwe_m) * np.minimum(f, 1.0), r0)
            st["ruwe_V" + t] = r0
        theta = cc["sep_kAU"] * 1e3 / dnew
        ruwe_max = np.fmax(st["ruwe1"], st["ruwe2"]); ruwe_max_V = np.fmax(st["ruwe_V1"], st["ruwe_V2"])
        Gf = np.fmax(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"])
        np.savez(os.path.join(SCR, f"ts1_syn_{wn}.npz"), template=idx, **{"c_" + k: v for k, v in cc.items()}, **{"s_" + k: v for k, v in st.items()},
                 theta=theta, ruwe_max=ruwe_max, ruwe_max_V=ruwe_max_V, Gfaint=Gf, q2_pass=ex["q2_pass"][idx])
        s = cc["sep_kAU"]
        jbs = np.searchsorted(EDGES, s, "right") - 1
        exs = dict(ruwe_max=ruwe_max, Gfaint=Gf, theta=theta, q2_pass=ex["q2_pass"][idx])
        lab, names, edg, cnts = K.cells_of(exs, s)
        cm_ = K.clean_mask(exs, s)
        inr = (s >= 0.3) & (s < 30)
        re_ = np.quantile(ruwe_max[inr], [1 / 3, 2 / 3]); ge_ = np.quantile(Gf[inr], [1 / 3, 2 / 3])
        cl2 = (ruwe_max <= re_[0]) & (Gf <= ge_[0]) & (theta > 2.0) & ex["q2_pass"][idx]
        syn_info[wn] = dict(n=int(len(idx)), close=int((s < 2).sum()), mid=int(((s >= 2) & (s < 30)).sum()), far=int((s >= 30).sum()),
                            cells=names, cell_counts=cnts, edges=edg, clean_close=int((cm_ & (s < 2)).sum()), clean_mid=int((cm_ & (s >= 2) & (s < 30)).sum()),
                            clean_theta2_close=int((cl2 & (s < 2)).sum()), clean_theta2_mid=int((cl2 & (s >= 2) & (s < 30)).sum()),
                            per_bin=[int((jbs == j).sum()) for j in range(NB)], median_Mtot=float(np.median(cc["M1_msun"] + cc["M2_msun"])),
                            median_d=float(np.median(dnew)), theta_close_median=float(np.median(theta[s < 2])) if (s < 2).any() else None,
                            frac_close_theta_lt_2=float(np.mean(theta[s < 2] < 2.0)) if (s < 2).any() else None,
                            ruwe_top_third_edge_V=1.0451, frac_close_ruwe_above_V_top_edge=float(np.mean(ruwe_max[s < 2] > 1.0451)) if (s < 2).any() else None)
        P("")
        P(f"  synthetic sample {wn} (seed {SEED_SYN}): {len(idx):,d} pairs (close {syn_info[wn]['close']:,d}, mid {syn_info[wn]['mid']:,d}, far "
          f"{syn_info[wn]['far']:,d}); median d {syn_info[wn]['median_d']:.0f} pc, median M_tot {syn_info[wn]['median_Mtot']:.2f}")
        P(f"    cells after the frozen merge rule: " + ", ".join(f"{nm} {a_}/{b_}" for nm, (a_, b_) in zip(names, cnts)))
        P(f"    CP1 clean set (own terciles, > 4 arcsec, Q2): close {syn_info[wn]['clean_close']}, mid {syn_info[wn]['clean_mid']}; "
          f"information > 2 arcsec: close {syn_info[wn]['clean_theta2_close']}, mid {syn_info[wn]['clean_theta2_mid']}")
        P(f"    close pairs: median theta {syn_info[wn]['theta_close_median']:.2f} arcsec; fraction below 2 arcsec {syn_info[wn]['frac_close_theta_lt_2']:.2f}")
    RES["synthetic"] = syn_info
    RES["wall_s"] = time.time() - t0
    P(f"  wall {time.time() - t0:.0f} s. " + HDR)
    json.dump(RES, open(os.path.join(HERE, "ts1_model.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ts1_model.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
