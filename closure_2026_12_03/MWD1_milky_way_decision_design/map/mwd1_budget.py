#!/usr/bin/env python3
"""MWD1 map: point-by-point error budget of the EXISTING Gaia DR4 self-built Milky Way curve (SB1, sb1_curve_a2.py).

INFORMATION ONLY. Nothing here changes any label, any frozen file or any scored measurement file. No data are fetched.
kappa = 1/2 FITTED; footings never pooled; not theory closed; adopts nothing.

    MWD1_OU=<Ou+24 supplement FITS> MWD1_PM=<sb1_pm_dr4.csv> python3 -B mwd1_budget.py [--quick]

Inputs are read from the two environment variables; only basenames and sha256 prefixes are printed.
Writes next to this file: mwd1_budget.out, mwd1_budget.json. The computation is in sb1_curve_a2_mwd1_copy.py
(a parameterised copy of the frozen script; the frozen script is hashed here, never edited, never run).

1. Baseline: the frozen DR4 curve (must equal sb1_dr4.json to 1e-9) and the post hoc h fit restricted to R < 34.5 kpc
   (must equal diag_h_fit_lt_34p5/sb1_dr4_diag.json to 1e-9).
2. One assumption at a time, relative to the R < 34.5 diagnostic, on the frozen 41 bin edges, same seed:
   a HNU; b h; c R0 (v_y scaled to keep v_y/R0) / v_y / v_x; d distance scale; e wedge, |z|; f the dropped cross term
   (estimated from the data); g the measurement-covariance correction.
3-5. Per-bin table, radial zones, comparison with the scored file's assigned errors, stars beyond 27.5 kpc.
"""
import hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import sb1_curve_a2_mwd1_copy as S

REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FROZEN_SCRIPT = os.path.join(REPO, "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py")
FROZEN_JSON = os.path.join(REPO, "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json")
MW = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way")
DIAG_JSON = os.path.join(MW, "diag_h_fit_lt_34p5/sb1_dr4_diag.json")
SCORED = os.path.join(MW, "frozen/sb1_dr4_mwb1.json")
SCORED_RAND = os.path.join(MW, "frozen/sb1_dr4_mwb1_random_only.json")
FROZEN_SHA = "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa"
RMAX_H = 34.5
QUICK = "--quick" in sys.argv[1:]
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def rel(p): return os.path.relpath(p, REPO)
def L(a): return [None if (x is None or (isinstance(x, float) and not math.isfinite(x))) else x for x in (np.asarray(a, dtype=float).tolist())]

ZONES = [(6.0, 10.0), (10.0, 15.0), (15.0, 22.0), (22.0, 27.5), (27.5, 1e9)]
ZNAME = ["6-10", "10-15", "15-22", "22-27.5", ">27.5"]


def main():
    t_all = time.time()
    ou, pmp = os.environ.get("MWD1_OU"), os.environ.get("MWD1_PM")
    if not ou or not pmp: raise SystemExit("set MWD1_OU and MWD1_PM")
    P("MWD1 map: error budget of the existing DR4 self-built curve (SB1). INFORMATION ONLY; changes no label.")
    P("kappa = 1/2 FITTED; footings never pooled; not theory closed; adopts nothing. No data fetched.")
    fs = S.sha(FROZEN_SCRIPT)
    P(f"frozen script {rel(FROZEN_SCRIPT)} sha256 {fs[:16]} ({'matches' if fs == FROZEN_SHA else 'DOES NOT MATCH'} 4b431be2...); not edited, not run")
    P(f"parameterised copy sb1_curve_a2_mwd1_copy.py sha256 {S.sha(os.path.join(HERE, 'sb1_curve_a2_mwd1_copy.py'))[:16]}")
    P(f"inputs: {os.path.basename(ou)} sha256 {S.sha(ou)[:16]}; {os.path.basename(pmp)} sha256 {S.sha(pmp)[:16]}")
    P(f"threads 2 (OMP/OPENBLAS/VECLIB/MKL); seed {S.SEED}; NMC {S.NMC}; NBOOT {S.NBOOT}")
    D = S.merge_dr4(S.load(ou), pmp)
    P(f"finite astrometry, parallax > 0, rv, alpha: {len(D['ra'])}")
    J = dict(note="MWD1 map, information only; changes no label", inputs=dict(ou=os.path.basename(ou), pm=os.path.basename(pmp)))

    # ---------------- 1. baselines ----------------
    t0 = time.time()
    fz = S.run(D, boot=True)
    t_full_boot = time.time() - t0
    F = json.load(open(FROZEN_JSON))
    sl = S.slope(fz["R"], fz["vc"]); sle = float(np.nanstd([S.slope(fz["R"], b) for b in fz["boots"]])); sl22 = S.slope(fz["R"], fz["vc"], 15.0, 22.0)
    dmax = max(np.max(np.abs(fz["R"] - F["R"])), np.max(np.abs(fz["vc"] - F["vc"])), np.max(np.abs(fz["lo"] - F["lo"])), np.max(np.abs(fz["hi"] - F["hi"])),
               abs(sl - F["slope_15_27p5"]), abs(sle - F["slope_err"]), abs(sl22 - F["slope_15_22"]))
    same_edges = [tuple(e) for e in F["edges"]] == [tuple(map(float, e)) for e in fz["edges"]]
    okF = dmax <= 1e-9 and same_edges and fz["n"] == F["n_disc"] and (math.isinf(fz["h"]) and math.isinf(F["h_vR2"]))
    P(f"\n1. BASELINE frozen: disc {fz['n']}, bins {len(fz['edges'])}, h {fz['h']}; max |diff| vs {rel(FROZEN_JSON)} = {dmax:.3g} "
      f"(R, v_c, 16/84 percentiles, slopes); edges identical {same_edges} -> {'REPRODUCED' if okF else 'NOT REPRODUCED'} (run {t_full_boot:.0f} s with bootstrap)")
    edges = [tuple(map(float, e)) for e in fz["edges"]]
    t0 = time.time()
    dg = S.run(D, hmode=("rmax", RMAX_H), edges=edges, boot=True, boot_fixed_h="self", keep_stars=True)
    t_diag = time.time() - t0
    G = json.load(open(DIAG_JSON))
    sl_d = S.slope(dg["R"], dg["vc"]); sle_d = float(np.nanstd([S.slope(dg["R"], b) for b in dg["boots"]])); sl22_d = S.slope(dg["R"], dg["vc"], 15.0, 22.0)
    dmax_d = max(np.max(np.abs(dg["R"] - G["R"])), np.max(np.abs(dg["vc"] - G["vc"])), np.max(np.abs(dg["lo"] - G["lo"])), np.max(np.abs(dg["hi"] - G["hi"])),
                 abs(dg["h"] - G["h_vR2"]), abs(sl_d - G["slope_15_27p5"]), abs(sle_d - G["slope_err"]), abs(sl22_d - G["slope_15_22"]))
    okG = dmax_d <= 1e-9
    hb = dg["h_boot"]; hfin = hb[np.isfinite(hb)]
    h16, h50, h84 = (float(np.percentile(np.where(np.isfinite(hb), hb, 1e9), q)) for q in (16, 50, 84))
    P(f"   diagnostic (h fit R < {RMAX_H}): h {dg['h']:.4f} kpc; max |diff| vs {rel(DIAG_JSON)} = {dmax_d:.3g} -> {'REPRODUCED' if okG else 'NOT REPRODUCED'} (run {t_diag:.0f} s)")
    P(f"   diagnostic bootstrap h: 16/50/84th = {h16:.2f} / {h50:.2f} / {h84:.2f} kpc; finite in {hfin.size} of {hb.size}; min {np.min(hfin):.2f} max {np.max(hfin):.2f}")
    J["baseline"] = dict(frozen=dict(reproduced=bool(okF), max_abs_diff=float(dmax), h=str(fz["h"]), n_disc=fz["n"], run_s=t_full_boot),
                         diag=dict(reproduced=bool(okG), max_abs_diff=float(dmax_d), h=float(dg["h"]), h_boot_16_50_84=[h16, h50, h84], run_s=t_diag))
    if not (okF and okG): P("BASELINE NOT REPRODUCED: the map stops here."); finish(J); return 1

    Rb, Vb, Nb = dg["R"], dg["vc"], dg["N"]; nb = len(Rb)
    hw_refit = 0.5 * (dg["hi"] - dg["lo"]); hw_held = 0.5 * (dg["hiF"] - dg["loF"]); hw_frozen = 0.5 * (fz["hi"] - fz["lo"])
    # smooth slope dV/dR of the diagnostic curve (weighted cubic over 6-27.5 kpc), used only to move a variant bin back to the baseline R
    m = Rb <= 27.5; w = 1.0 / np.maximum(hw_held[m], 0.3)
    cub = np.polyfit(Rb[m], Vb[m], 3, w=w); dV = np.polyder(cub)
    P(f"   smooth dV/dR of the diagnostic curve (weighted cubic, 6-27.5 kpc): {np.polyval(dV, 8.2):+.2f} at 8.2, {np.polyval(dV, 15):+.2f} at 15, "
      f"{np.polyval(dV, 20):+.2f} at 20, {np.polyval(dV, 25):+.2f} km/s/kpc at 25 kpc")

    st = dg["stars"]
    def est_only(**kw):
        """estimator-only change: the transform and Monte Carlo are those of the diagnostic run (bit-identical to a rerun)."""
        Rm, vc, h, vR2, vp2, N = S.curve(st["R"], st["vR"], st["vphi"], kw.get("CRR", st["CRR"]), kw.get("Cpp", st["Cpp"]), edges,
                                         kw.get("hnu", S.HNU), kw.get("hmode", ("rmax", RMAX_H)), 3)
        return dict(R=Rm, vc=vc, h=h, N=N, n=len(st["R"]))
    def full(**kw):
        kw.setdefault("hmode", ("rmax", RMAX_H))
        return S.run(D, edges=edges, nmin_eval_main=3, **kw)
    # star-tagged: the diagnostic's own stars, each kept in its diagnostic bin (no membership reshuffle)
    DM = dg["disc_mask"]; LAB = np.full(DM.size, -1)
    Rd = st["R"]; li = np.full(Rd.size, -1)
    for i, (a, b) in enumerate(edges): li[(Rd >= a) & (Rd < b)] = i
    LAB[np.where(DM)[0]] = li
    tag = lambda **kw: full(fixed_disc=DM, labels_all=LAB, **kw)
    hd = ("fixed", float(dg["h"]))

    vy_scale = lambda r0: S.VSUN[1] * r0 / S.R0
    VAR = [  # key, group, label, function, primary-pair membership
        ("hnu2.5", "a_HNU", "HNU 2.5 kpc", lambda: est_only(hnu=2.5)),
        ("hnu3.5", "a_HNU", "HNU 3.5 kpc", lambda: est_only(hnu=3.5)),
        ("hnu2.0", "a_HNU_info", "HNU 2.0 kpc (info)", lambda: est_only(hnu=2.0)),
        ("hnu4.0", "a_HNU_info", "HNU 4.0 kpc (info)", lambda: est_only(hnu=4.0)),
        ("h15", "b_h_info", "h fixed 15 kpc (info)", lambda: est_only(hmode=("fixed", 15.0))),
        ("h25", "b_h_info", "h fixed 25 kpc (Ou+24) (info)", lambda: est_only(hmode=("fixed", 25.0))),
        ("h40", "b_h_info", "h fixed 40 kpc (info)", lambda: est_only(hmode=("fixed", 40.0))),
        ("h_p16", "b_h", f"h fixed at bootstrap 16th pct {h16:.2f}", lambda: est_only(hmode=("fixed", h16))),
        ("h_p84", "b_h", f"h fixed at bootstrap 84th pct {h84:.2f}", lambda: est_only(hmode=("fixed", h84))),
        ("nocov", "g_info", "C_RR = C_phiphi = 0 (info)", lambda: est_only(CRR=np.zeros_like(st["CRR"]), Cpp=np.zeros_like(st["Cpp"]))),
        ("R0_8.122", "c_R0", f"R0 8.122, v_y {vy_scale(8.122):.2f}", lambda: full(r0=8.122, vsun=(S.VSUN[0], vy_scale(8.122), S.VSUN[2]))),
        ("R0_8.275", "c_R0", f"R0 8.275, v_y {vy_scale(8.275):.2f}", lambda: full(r0=8.275, vsun=(S.VSUN[0], vy_scale(8.275), S.VSUN[2]))),
        ("R0_8.34", "c_R0_info", f"R0 8.34, v_y {vy_scale(8.34):.2f} (info)", lambda: full(r0=8.34, vsun=(S.VSUN[0], vy_scale(8.34), S.VSUN[2]))),
        ("vy+3", "c_vy", "v_y +3 km/s at R0 8.178", lambda: full(vsun=(S.VSUN[0], S.VSUN[1] + 3, S.VSUN[2]))),
        ("vy-3", "c_vy", "v_y -3 km/s at R0 8.178", lambda: full(vsun=(S.VSUN[0], S.VSUN[1] - 3, S.VSUN[2]))),
        ("vx+1", "c_vx", "v_x +1 km/s", lambda: full(vsun=(S.VSUN[0] + 1, S.VSUN[1], S.VSUN[2]))),
        ("vx-1", "c_vx", "v_x -1 km/s", lambda: full(vsun=(S.VSUN[0] - 1, S.VSUN[1], S.VSUN[2]))),
        ("plx1.02", "d_dist", "parallax x 1.02 (distances -2 %)", lambda: full(plx_spec=("const", 1.02))),
        ("plx0.98", "d_dist", "parallax x 0.98 (distances +2 %)", lambda: full(plx_spec=("const", 0.98))),
        ("plxd-", "d_dist", "parallax x (1 - 0.03 d/10 kpc)", lambda: full(plx_spec=("dlin", -0.03))),
        ("plxd+", "d_dist", "parallax x (1 + 0.03 d/10 kpc)", lambda: full(plx_spec=("dlin", +0.03))),
        ("plx1.05", "d_dist_info", "parallax x 1.05 (info)", lambda: full(plx_spec=("const", 1.05))),
        ("plx0.95", "d_dist_info", "parallax x 0.95 (info)", lambda: full(plx_spec=("const", 0.95))),
        ("wedge15", "e_info", "wedge +-15 deg (info)", lambda: full(wedge=15.0)),
        ("wedge45", "e_info", "wedge +-45 deg (info)", lambda: full(wedge=45.0)),
        ("z0.5", "e_info", "|z| < 0.5 kpc at all R, flare allowance dropped (info)", lambda: full(zmax=0.5, keep_flare=False)),
        ("z0.5flare", "e_info", "|z| < 0.5 kpc or |z|/R < tan 6 deg (info)", lambda: full(zmax=0.5)),
        ("trim5", "g_info", "five lowest parallax-S/N stars per bin removed (info)", lambda: full(trim_low_snr=5)),
        ("R0_8.122_t", "c_R0_tag", "R0 8.122 (v_y scaled), star-tagged", lambda: tag(r0=8.122, vsun=(S.VSUN[0], vy_scale(8.122), S.VSUN[2]))),
        ("R0_8.275_t", "c_R0_tag", "R0 8.275 (v_y scaled), star-tagged", lambda: tag(r0=8.275, vsun=(S.VSUN[0], vy_scale(8.275), S.VSUN[2]))),
        ("R0_8.34_t", "c_R0_tag_info", "R0 8.34 (v_y scaled), star-tagged (info)", lambda: tag(r0=8.34, vsun=(S.VSUN[0], vy_scale(8.34), S.VSUN[2]))),
        ("plx1.02_t", "d_dist_tag", "parallax x 1.02, star-tagged", lambda: tag(plx_spec=("const", 1.02))),
        ("plx0.98_t", "d_dist_tag", "parallax x 0.98, star-tagged", lambda: tag(plx_spec=("const", 0.98))),
        ("plxd-_t", "d_dist_tag", "parallax x (1 - 0.03 d/10 kpc), star-tagged", lambda: tag(plx_spec=("dlin", -0.03))),
        ("plxd+_t", "d_dist_tag", "parallax x (1 + 0.03 d/10 kpc), star-tagged", lambda: tag(plx_spec=("dlin", +0.03))),
        ("plx1.05_t", "d_dist_tag_info", "parallax x 1.05, star-tagged (info)", lambda: tag(plx_spec=("const", 1.05))),
        ("plx0.95_t", "d_dist_tag_info", "parallax x 0.95, star-tagged (info)", lambda: tag(plx_spec=("const", 0.95))),
        ("plx1.02_th", "d_dist_tag_info", "parallax x 1.02, star-tagged, h held 21.74 (info)", lambda: tag(plx_spec=("const", 1.02), hmode=hd)),
        ("plx0.98_th", "d_dist_tag_info", "parallax x 0.98, star-tagged, h held 21.74 (info)", lambda: tag(plx_spec=("const", 0.98), hmode=hd)),
        ("nocov_hh", "g_info", "C_RR = C_phiphi = 0, h held 21.74 (info)", lambda: est_only(CRR=np.zeros_like(st["CRR"]), Cpp=np.zeros_like(st["Cpp"]), hmode=hd)),
        ("trim5_hh", "g_info", "five lowest-S/N stars per bin removed, h held 21.74 (info)", lambda: full(trim_low_snr=5, hmode=hd)),
        ("wedge15_hh", "e_info", "wedge +-15 deg, h held 21.74 (info)", lambda: full(wedge=15.0, hmode=hd)),
        ("wedge45_hh", "e_info", "wedge +-45 deg, h held 21.74 (info)", lambda: full(wedge=45.0, hmode=hd)),
        ("z0.5_hh", "e_info", "|z| < 0.5 kpc at all R, h held 21.74 (info)", lambda: full(zmax=0.5, keep_flare=False, hmode=hd)),
    ]
    NINJ = 10
    for j in range(NINJ):
        VAR.append((f"inj{j}", "x_inj", f"parallax noise re-injected, draw {j} (info)", (lambda jj: (lambda: full(plx_noise_seed=777000 + jj)))(j)))
    EST = {"hnu2.5", "hnu3.5", "hnu2.0", "hnu4.0", "h15", "h25", "h40", "h_p16", "h_p84", "nocov", "nocov_hh"}
    if QUICK: VAR = [v for v in VAR if v[0] in ("hnu2.5", "R0_8.275")]
    P(f"\n2. VARIANTS ({len(VAR)}), one assumption at a time, relative to the diagnostic; frozen 41 bin edges; same seed; one process, 2 threads")
    RES = {}
    for key, grp, lab, fn in VAR:
        t0 = time.time(); r = fn(); dt = time.time() - t0
        Rv, Vv = np.asarray(r["R"], float), np.asarray(r["vc"], float)
        raw = Vv - Vb
        dfix = raw - np.polyval(dV, Rb) * (Rv - Rb)          # back to the baseline R along the smooth curve
        sv = S.slope(Rv, Vv); sv22 = S.slope(Rv, Vv, 15.0, 22.0)
        v20 = float(np.interp(20.0, Rv[np.isfinite(Vv)], Vv[np.isfinite(Vv)])); vr0 = float(np.interp(S.R0, Rv[np.isfinite(Vv)], Vv[np.isfinite(Vv)]))
        RES[key] = dict(group=grp, label=lab, kind=("estimator-only" if key in EST else "full rerun"), h=float(r["h"]), n=int(r["n"]), N=np.asarray(r["N"]).tolist(), R=L(Rv), V=L(Vv), dV_raw=L(raw), dV=L(dfix),
                        dV_pct=L(100 * dfix / Vb), slope_15_27p5=sv, slope_15_22=sv22, V20=v20, VcR0=vr0, run_s=dt)
        P(f"   {key:10s} {lab:58s} n {r['n']:6d}  h {r['h']:7.2f}  dV@6.25 {dfix[0]:+6.2f}  @8.22 {dfix[4]:+6.2f}  @15.23 {dfix[18]:+6.2f}  "
          f"@20.23 {dfix[28]:+6.2f}  @26.91 {dfix[38]:+7.2f} km/s  ({dt:.0f} s)")
    # noise re-injection: mean over draws estimates, to first order, the bias the existing parallax noise already causes
    inj = [k for k in RES if k.startswith("inj")]
    if inj:
        M = np.array([RES[k]["dV_pct"] for k in inj], dtype=float)
        mu = np.nanmean(M, axis=0); se = np.nanstd(M, axis=0, ddof=1) / np.sqrt(np.sum(np.isfinite(M), axis=0))
        RES["inj_mean"] = dict(group="x_inj", label=f"parallax noise re-injection, mean of {len(inj)} draws (info)", kind="summary",
                               dV_pct=L(mu), dV_pct_se=L(se), dV=L(mu * Vb / 100), slope_15_27p5=float(np.nanmean([RES[k]["slope_15_27p5"] for k in inj])),
                               slope_15_22=float(np.nanmean([RES[k]["slope_15_22"] for k in inj])), V20=float(np.nanmean([RES[k]["V20"] for k in inj])),
                               VcR0=float(np.nanmean([RES[k]["VcR0"] for k in inj])), N=np.nanmean([RES[k]["N"] for k in inj], axis=0).tolist(), run_s=0.0)
        P(f"   inj_mean   parallax noise re-injected ({len(inj)} draws), mean dV %: @6.25 {mu[0]:+.2f}+-{se[0]:.2f}  @8.22 {mu[4]:+.2f}+-{se[4]:.2f}  "
          f"@15.23 {mu[18]:+.2f}+-{se[18]:.2f}  @20.23 {mu[28]:+.2f}+-{se[28]:.2f}  @23.26 {mu[34]:+.2f}+-{se[34]:.2f}  @26.91 {mu[38]:+.2f}+-{se[38]:.2f}")
    base = dict(slope_15_27p5=sl_d, slope_15_22=sl22_d, slope_err=sle_d,
                V20=float(np.interp(20.0, Rb, Vb)), VcR0=float(np.interp(S.R0, Rb, Vb)))

    # ---------------- 2f. the dropped cross term, estimated from the data (information) ----------------
    P("\n2f. DROPPED CROSS TERM (R/nu) d(nu <v_R v_z>)/dz, estimated from the data (information; no rerun needed)")
    P("    per bin: slope a of (v_R v_z - C_Rz) against z (OLS); bound T = R a (the d<v_R v_z>/dz piece; for a vertically complete")
    P("    exponential sample the nu-gradient piece cancels it on average, so the true term lies between about 0 and T);")
    P("    reference: spherical alignment gives R a = <v_R^2> - <v_z^2>. Including the term changes v_c^2 by -T.")
    X = []
    for i, (a, b) in enumerate(edges):
        mm = (st["R"] >= a) & (st["R"] < b)
        rows = {}
        for tag, sub in (("all", mm), ("snr5", mm & (st["snr"] >= 5))):
            zz = st["z"][sub]; yy = st["vR"][sub] * st["vz"][sub] - st["CRz"][sub]; k = zz.size
            if k >= 5 and np.ptp(zz) > 0:
                A = np.vstack([zz, np.ones_like(zz)]).T; coef, res, *_ = np.linalg.lstsq(A, yy, rcond=None)
                resid = yy - A @ coef; s2 = resid @ resid / max(k - 2, 1); cov = s2 * np.linalg.inv(A.T @ A)
                aa, ea = float(coef[0]), float(math.sqrt(cov[0, 0]))
            else: aa, ea = float("nan"), float("nan")
            rows[tag] = (aa, ea, k)
        vz2 = float(np.mean(st["vz"][mm] ** 2) - np.mean(st["Czz"][mm])); vr2 = float(dg["vR2"][i])
        T = Rb[i] * rows["all"][0]; Ts = vr2 - vz2
        dT = math.sqrt(max(Vb[i] ** 2 - T, 0)) - Vb[i] if math.isfinite(T) else float("nan")
        dTs = math.sqrt(max(Vb[i] ** 2 - Ts, 0)) - Vb[i]
        T5 = Rb[i] * rows["snr5"][0]; dT5 = math.sqrt(max(Vb[i] ** 2 - T5, 0)) - Vb[i] if math.isfinite(T5) else float("nan")
        X.append(dict(R=float(Rb[i]), N=int(Nb[i]), mean_abs_z=float(np.mean(np.abs(st["z"][mm]))), a=rows["all"][0], a_err=rows["all"][1],
                      a_snr5=rows["snr5"][0], a_snr5_err=rows["snr5"][1], T=T, dV_T=dT, dV_T_pct=100 * dT / Vb[i], dV_T_snr5=dT5,
                      dV_T_snr5_pct=100 * dT5 / Vb[i], vR2=vr2, vz2=vz2, T_sph=Ts, dV_sph=dTs, dV_sph_pct=100 * dTs / Vb[i]))
    for x in X:
        if True:
            P(f"   R {x['R']:6.2f} N {x['N']:5d} <|z|> {x['mean_abs_z']:5.2f}  a {x['a']:+9.1f} +- {x['a_err']:7.1f} (S/N>=5: {x['a_snr5']:+9.1f} +- {x['a_snr5_err']:7.1f}) "
              f"km2/s2/kpc  T {x['T']:+9.0f}  dV {x['dV_T']:+6.2f} ({x['dV_T_pct']:+5.2f} %)  [S/N>=5 {x['dV_T_snr5']:+6.2f}]  sph.align dV {x['dV_sph']:+6.2f} ({x['dV_sph_pct']:+5.2f} %)")
    # calibrate the spherical-alignment reference on the well-measured bins (N >= 100, S/N >= 5 stars): a_meas = k a_sph
    asph = np.array([x["T_sph"] / x["R"] for x in X]); am = np.array([x["a_snr5"] for x in X]); ae = np.array([x["a_snr5_err"] for x in X])
    wm = np.array([x["N"] >= 100 for x in X]) & np.isfinite(am) & np.isfinite(ae) & (ae > 0)
    kk = float(np.sum(am[wm] * asph[wm] / ae[wm] ** 2) / np.sum(asph[wm] ** 2 / ae[wm] ** 2)); ek = float(1.0 / math.sqrt(np.sum(asph[wm] ** 2 / ae[wm] ** 2)))
    chi_sph = float(np.sum(((am[wm] - asph[wm]) / ae[wm]) ** 2)); chi_0 = float(np.sum((am[wm] / ae[wm]) ** 2)); nw = int(wm.sum())
    P(f"   bins with N >= 100 ({nw}): measured slope a (S/N >= 5) vs spherical alignment: a = k a_sph with k = {kk:.2f} +- {ek:.2f}; "
      f"chi2 vs a_sph {chi_sph:.1f}, vs a = 0 {chi_0:.1f} for {nw} bins")
    P("   the per-bin T is noise-dominated beyond about 16 kpc (and at 6.75, 8.76 kpc a few stars dominate); the budget's cross-term column")
    P("   uses the spherical-alignment value (|dV_sph|) as the bound, which the well-measured bins follow; the true term, with the")
    P("   vertical-density gradient piece, lies between about -0.7 and +1 times it for this sample's <|z|> (h_z 0.3-0.9 kpc).")
    J["cross_term"] = dict(bins=X, k_meas_over_sph=kk, k_err=ek, chi2_vs_sph=chi_sph, chi2_vs_zero=chi_0, n_bins_used=nw)

    # ---------------- 3. per-bin budget ----------------
    groups_primary = dict(HNU=["hnu2.5", "hnu3.5"], h=["h_p16", "h_p84"], R0=["R0_8.122_t", "R0_8.275_t"], vy=["vy+3", "vy-3"], vx=["vx+1", "vx-1"],
                          dist=["plx1.02_t", "plx0.98_t", "plxd-_t", "plxd+_t"])
    groups_info = dict(HNU_2_4=["hnu2.0", "hnu4.0"], h_15_25_40=["h15", "h25", "h40"], R0_8p34=["R0_8.34_t"], R0_full=["R0_8.122", "R0_8.275"],
                       dist_full=["plx1.02", "plx0.98", "plxd-", "plxd+"], dist_5pct=["plx1.05_t", "plx0.95_t"], dist_2pct_hheld=["plx1.02_th", "plx0.98_th"],
                       wedge15=["wedge15"], wedge45=["wedge45"], z0p5=["z0.5"], z0p5flare=["z0.5flare"], nocov=["nocov"], trim5=["trim5"],
                       wedge15_hh=["wedge15_hh"], wedge45_hh=["wedge45_hh"], z0p5_hh=["z0.5_hh"], nocov_hh=["nocov_hh"], trim5_hh=["trim5_hh"],
                       plx_reinject=["inj_mean"])
    have = lambda ks: all(k in RES for k in ks)
    def term(ks):
        M = np.array([RES[k]["dV_pct"] for k in ks], dtype=float)
        A = np.abs(M); A[~np.isfinite(A)] = -1
        j = np.argmax(A, axis=0); v = np.abs(M[j, np.arange(M.shape[1])]); v[np.max(A, axis=0) < 0] = np.nan
        return v
    TERM = {g: term(ks) for g, ks in groups_primary.items() if have(ks)}
    INFO = {g: term(ks) for g, ks in groups_info.items() if have(ks)}
    INFO["cross_T"] = np.array([abs(x["dV_sph_pct"]) for x in X])
    INFO["cross_T_meas"] = np.array([abs(x["dV_T_snr5_pct"]) for x in X])
    names = list(TERM)
    SYS = np.sqrt(np.nansum(np.array([TERM[g] ** 2 for g in names]), axis=0)) if names else np.full(nb, np.nan)
    rnd_held = 100 * hw_held / Vb; rnd_refit = 100 * hw_refit / Vb; rnd_frozen = 100 * hw_frozen / Vb
    # subsample noise expected for the sample-changing information variants: sigma_full * sqrt(N_full/N_sub - 1)
    for k in ("wedge15", "wedge45", "z0.5", "z0.5flare", "trim5", "wedge15_hh", "wedge45_hh", "z0.5_hh", "trim5_hh"):
        if k in RES:
            Ns = np.asarray(RES[k]["N"], float)
            with np.errstate(divide="ignore", invalid="ignore"):
                RES[k]["expected_noise_pct"] = L(rnd_held * np.sqrt(np.abs(Nb / Ns - 1.0)))
    sc = json.load(open(SCORED))["curve"]; scr = json.load(open(SCORED_RAND))["curve"]
    nsc = len(sc["R"]); assigned_frac = np.array([0.03 if r <= 22.0 else 0.15 for r in sc["R"]])
    assert np.allclose(np.array(sc["sigma_stat"]), np.hypot(np.array(scr["sigma_stat"]), assigned_frac * np.array(sc["V"])), rtol=0, atol=1e-9), "scored file is not hw (+) 3%/15%"
    P("\n3. PER-BIN BUDGET (percent of V_diag; delta V moved back to the baseline R along the smooth curve; systematic terms = max |dV| of each pair)")
    P("   random: h-held = bootstrap half-width with h fixed at 21.74 (sampling only); refit = the diagnostic's own bootstrap (h refit per resample)")
    hdr = "   " + f"{'R':>6s} {'N':>5s} {'V_froz':>7s} {'V_diag':>7s} {'rnd_held':>8s} {'rnd_ref':>7s} " + " ".join(f"{g:>6s}" for g in names) + f" {'SYS':>6s} {'dominant':>8s} | " \
          + " ".join(f"{g:>7s}" for g in ("cross_T", "nocovhh", "trim5hh", "wdg15hh", "wdg45hh", "z0p5hh", "distful", "reinj")) + f" | {'assigned':>8s}"
    P(hdr)
    rows = []
    for i in range(nb):
        d = {g: float(TERM[g][i]) for g in names}
        dom = max(d, key=lambda g: (d[g] if math.isfinite(d[g]) else -1)) if d else ""
        asg = (0.03 if Rb[i] <= 22.0 else 0.15) * 100 if i < nsc else float("nan")
        row = dict(R=float(Rb[i]), N=int(Nb[i]), V_frozen=float(fz["vc"][i]), V_diag=float(Vb[i]), rnd_held_pct=float(rnd_held[i]), rnd_refit_pct=float(rnd_refit[i]),
                   rnd_frozen_pct=float(rnd_frozen[i]), terms_pct=d, SYS_pct=float(SYS[i]), dominant=dom,
                   info_pct={g: float(INFO[g][i]) for g in INFO}, assigned_bin_sys_pct=asg,
                   assigned_total_pct=(100 * sc["sigma_stat"][i] / sc["V"][i]) if i < nsc else float("nan"))
        rows.append(row)
        P("   " + f"{Rb[i]:6.2f} {Nb[i]:5d} {fz['vc'][i]:7.2f} {Vb[i]:7.2f} {rnd_held[i]:8.2f} {rnd_refit[i]:7.2f} " + " ".join(f"{d[g]:6.2f}" for g in names)
          + f" {SYS[i]:6.2f} {dom:>8s} | " + " ".join(f"{INFO.get(g, np.full(nb, np.nan))[i]:7.2f}" for g in ("cross_T", "nocov_hh", "trim5_hh", "wedge15_hh", "wedge45_hh", "z0p5_hh", "dist_full", "plx_reinject"))
          + f" | {asg:8.1f}")
    J["per_bin"] = rows

    # coherent vs bin-to-bin: signed delta of one member per term, fitted as c0 + c1 (R - 15)/10 over the scored bins
    P("\n   COHERENCE (signed dV % of one member per term, scored bins 6-27.5 kpc, weights 1/rnd_held^2):")
    P("   fit dV% = c0 + c1 (R - 15 kpc)/10 kpc; rms_res = weighted rms of the residual; 'coherent' if rms_res < 0.25 max(|c0|, |c1|)")
    COH = {}
    for k in ["hnu2.5", "hnu3.5", "h_p16", "h_p84", "vy+3", "vy-3", "vx+1", "vx-1", "R0_8.122_t", "R0_8.275_t", "R0_8.34_t", "plx1.02_t", "plx0.98_t", "plxd-_t", "plxd+_t",
              "plx1.05_t", "plx0.95_t", "plx1.02_th", "plx0.98_th", "R0_8.122", "R0_8.275", "R0_8.34", "plx1.02", "plx0.98", "plxd-", "plxd+", "plx1.05", "plx0.95",
              "hnu2.0", "hnu4.0", "h15", "h25", "h40", "nocov", "nocov_hh", "trim5", "trim5_hh", "wedge15", "wedge15_hh", "wedge45", "wedge45_hh", "z0.5", "z0.5_hh", "z0.5flare",
              "inj_mean"]:
        if k not in RES: continue
        y = np.array(RES[k]["dV_pct"], float)[:nsc]; x = (Rb[:nsc] - 15.0) / 10.0; ww = 1.0 / np.maximum(rnd_held[:nsc], 0.05) ** 2
        ok = np.isfinite(y)
        if ok.sum() < 3: continue
        W = np.sqrt(ww[ok]); A = np.vstack([np.ones(ok.sum()), x[ok]]).T
        c, *_ = np.linalg.lstsq(A * W[:, None], y[ok] * W, rcond=None)
        res = y[ok] - A @ c; rms = float(np.sqrt(np.sum(ww[ok] * res ** 2) / np.sum(ww[ok])))
        coh = rms < 0.25 * max(abs(c[0]), abs(c[1]))
        COH[k] = dict(c0_pct=float(c[0]), c1_pct_per_10kpc=float(c[1]), rms_res_pct=rms, coherent=bool(coh),
                      dslope_15_27p5=RES[k]["slope_15_27p5"] - base["slope_15_27p5"], dslope_15_22=RES[k]["slope_15_22"] - base["slope_15_22"],
                      dV20=RES[k]["V20"] - base["V20"], dVcR0=RES[k]["VcR0"] - base["VcR0"])
        P(f"   {k:10s} c0 {c[0]:+6.2f} %  c1 {c[1]:+6.2f} %/10kpc  rms_res {rms:5.2f} %  -> {'COHERENT' if coh else 'bin-to-bin':10s}  "
          f"dslope15-27.5 {COH[k]['dslope_15_27p5']:+.4f}  dslope15-22 {COH[k]['dslope_15_22']:+.4f}  dV20 {COH[k]['dV20']:+5.2f}  dVc(R0) {COH[k]['dVcR0']:+5.2f} km/s")
    P(f"   diagnostic baseline: slope 15-27.5 {base['slope_15_27p5']:.4f} +- {base['slope_err']:.4f} (SB1 bootstrap), 15-22 {base['slope_15_22']:.4f}; "
      f"V20 {base['V20']:.2f}; Vc(R0) {base['VcR0']:.2f} km/s")
    # cross term (spherical-alignment value, signed: including the term lowers v_c) as a coherent shape
    ysp = np.array([x["dV_sph_pct"] for x in X])[:nsc]; x_ = (Rb[:nsc] - 15.0) / 10.0; ww = 1.0 / np.maximum(rnd_held[:nsc], 0.05) ** 2
    W = np.sqrt(ww); A = np.vstack([np.ones(nsc), x_]).T; c, *_ = np.linalg.lstsq(A * W[:, None], ysp * W, rcond=None)
    Vx = Vb * (1 + np.array([x["dV_sph_pct"] for x in X]) / 100)
    COH["cross_sph"] = dict(c0_pct=float(c[0]), c1_pct_per_10kpc=float(c[1]), dslope_15_27p5=S.slope(Rb, Vx) - base["slope_15_27p5"],
                            dslope_15_22=S.slope(Rb, Vx, 15.0, 22.0) - base["slope_15_22"])
    P(f"   cross_sph  c0 {c[0]:+6.2f} %  c1 {c[1]:+6.2f} %/10kpc (term included with the spherical-alignment value)  "
      f"dslope15-27.5 {COH['cross_sph']['dslope_15_27p5']:+.4f}  dslope15-22 {COH['cross_sph']['dslope_15_22']:+.4f}")
    # per primary group: the member with the larger |c0|, and the larger |c1|
    GC = {}
    for g, ks in groups_primary.items():
        cs = [COH[k] for k in ks if k in COH]
        if not cs: continue
        GC[g] = dict(norm_pct=max(abs(c_["c0_pct"]) for c_ in cs), tilt_pct_per_10kpc=max(abs(c_["c1_pct_per_10kpc"]) for c_ in cs),
                     rms_res_pct=max(c_["rms_res_pct"] for c_ in cs), dslope_15_27p5=max(abs(c_["dslope_15_27p5"]) for c_ in cs),
                     dslope_15_22=max(abs(c_["dslope_15_22"]) for c_ in cs))
    if GC:
        qn = math.sqrt(sum(v["norm_pct"] ** 2 for v in GC.values())); qt = math.sqrt(sum(v["tilt_pct_per_10kpc"] ** 2 for v in GC.values()))
        qs = math.sqrt(sum(v["dslope_15_27p5"] ** 2 for v in GC.values())); qs22 = math.sqrt(sum(v["dslope_15_22"] ** 2 for v in GC.values()))
        P("   per primary term (larger member): " + "; ".join(f"{g} norm {v['norm_pct']:.2f} % tilt {v['tilt_pct_per_10kpc']:.2f} %/10kpc "
                                                         f"res {v['rms_res_pct']:.2f} % dslope {v['dslope_15_27p5']:.4f}" for g, v in GC.items()))
        P(f"   quadrature over primary terms: coherent normalisation {qn:.2f} % (assigned common 3 %), tilt {qt:.2f} %/10 kpc; "
          f"slope 15-27.5 shift {qs:.4f}, 15-22 shift {qs22:.4f} (SB1 bootstrap slope error {base['slope_err']:.4f})")
        GC["_quadrature"] = dict(norm_pct=qn, tilt_pct_per_10kpc=qt, dslope_15_27p5=qs, dslope_15_22=qs22)
    J["coherence"] = COH; J["coherence_by_term"] = GC; J["baseline_summary"] = base

    # ---------------- zones ----------------
    P("\n   ZONES (median over the zone's bins, percent of V; stars = sum of bin N)")
    Z = []
    P("   " + f"{'zone':>8s} {'bins':>4s} {'stars':>6s} {'rnd_held':>8s} {'rnd_ref':>7s} " + " ".join(f"{g:>6s}" for g in names) + f" {'SYS':>6s} {'dom':>6s} {'cross_T':>7s} | "
          f"{'asg_sys':>7s} {'asg_tot':>7s} {'map_tot':>7s} {'ratio':>6s}")
    for (lo, hi), zn in zip(ZONES, ZNAME):
        k = [i for i in range(nb) if lo <= Rb[i] < hi]
        if not k: continue
        med = lambda a: float(np.nanmedian(np.asarray(a, float)[k]))
        tm = {g: med(TERM[g]) for g in names}; dom = max(tm, key=lambda g: tm[g]) if tm else ""
        map_tot = float(np.nanmedian(np.hypot(rnd_held, SYS)[k]))
        ks = [i for i in k if i < nsc]
        asg_tot = float(np.median([100 * sc["sigma_stat"][i] / sc["V"][i] for i in ks])) if ks else float("nan")
        asg_sys = float(np.median([assigned_frac[i] * 100 for i in ks])) if ks else float("nan")
        z = dict(zone=zn, bins=len(k), stars=int(np.sum(Nb[k])), rnd_held_pct=med(rnd_held), rnd_refit_pct=med(rnd_refit), terms_pct=tm, SYS_pct=med(SYS),
                 dominant=dom, cross_T_pct=med(INFO["cross_T"]), info_pct={g: med(INFO[g]) for g in INFO}, assigned_sys_pct=asg_sys, assigned_total_pct=asg_tot,
                 mapped_total_pct=map_tot, ratio_assigned_over_mapped=asg_tot / map_tot if ks else float("nan"))
        Z.append(z)
        P("   " + f"{zn:>8s} {len(k):4d} {z['stars']:6d} {z['rnd_held_pct']:8.2f} {z['rnd_refit_pct']:7.2f} " + " ".join(f"{tm[g]:6.2f}" for g in names)
          + f" {z['SYS_pct']:6.2f} {dom:>6s} {z['cross_T_pct']:7.2f} | {asg_sys:7.1f} {asg_tot:7.2f} {map_tot:7.2f} {z['ratio_assigned_over_mapped']:6.2f}")
    for z in Z:
        lo, hi = ZONES[ZNAME.index(z["zone"])]
        k = [i for i in range(nb) if lo <= Rb[i] < hi]
        z["expected_subsample_noise_pct"] = {v: float(np.nanmedian(np.asarray(RES[v]["expected_noise_pct"], float)[k])) for v in RES if "expected_noise_pct" in RES[v]}
    P("   expected subsample noise of the sample-changing info variants (median per zone, %): " + "; ".join(
        f"{z['zone']}: " + ", ".join(f"{v} {x:.2f}" for v, x in z["expected_subsample_noise_pct"].items() if v.endswith("_hh")) for z in Z))
    P("   information terms per zone (median |dV| %, not in SYS): " )
    for z in Z:
        P(f"   {z['zone']:>8s} " + "  ".join(f"{g} {v:.2f}" for g, v in z["info_pct"].items()) + f"  | assigned sys / mapped SYS = {z['assigned_sys_pct'] / z['SYS_pct']:.1f}")
    J["zones"] = Z
    P("   asg_sys = assigned per-bin systematic (3 % / 15 %); asg_tot = scored sigma_stat / V (frozen half-width (+) asg_sys); map_tot = rnd_held (+) SYS;")
    P("   all exclude the scored file's 3 % common normalisation, which enters once more as a fully correlated term.")

    # ---------------- 5. stars beyond 27.5 kpc ----------------
    Ra, za = dg["all_RZ"]; dnr = dg["disc_noR"]; snr_all = dg["all_snr"]; frac = 1.0 / snr_all
    P("\n5. STARS BEYOND 27.5 kpc (frozen frame; spectrophotometric distances)")
    SB = {}
    for lab, msk in (("all rows (finite astrometry)", np.ones_like(Ra, bool)), ("disc cuts (alpha, |v_z|, |z|, wedge)", dnr)):
        for lim in (22.0, 27.5, 34.5):
            mm = msk & (Ra > lim)
            fr_ = frac[mm]
            SB[f"{lab}|R>{lim}"] = dict(n=int(mm.sum()), frac_err_median=float(np.median(fr_)) if fr_.size else None,
                                         frac_err_p16=float(np.percentile(fr_, 16)) if fr_.size else None, frac_err_p84=float(np.percentile(fr_, 84)) if fr_.size else None)
            if fr_.size:
                P(f"   {lab:38s} R > {lim:4.1f}: {mm.sum():5d} stars; sigma_plx/plx median {np.median(fr_):.3f} (16-84th {np.percentile(fr_, 16):.3f}-{np.percentile(fr_, 84):.3f})")
            else:
                P(f"   {lab:38s} R > {lim:4.1f}: 0 stars")
    cu = dg["cuts"]; far = Ra > 27.5
    P(f"   cut flow among the {far.sum()} rows with R > 27.5 kpc: alpha < 0.12 alone {np.sum(far & cu['alpha'])}; |v_z| < 100 alone {np.sum(far & cu['vz'])}; "
      f"|z| cut alone {np.sum(far & cu['z'])}; wedge +-30 alone {np.sum(far & cu['wedge'])}; wedge + |z| {np.sum(far & cu['wedge'] & cu['z'])}; "
      f"wedge + |z| + alpha {np.sum(far & cu['wedge'] & cu['z'] & cu['alpha'])}; all four {np.sum(far & dnr)}")
    SB["cutflow_R_gt_27p5"] = dict(n=int(far.sum()), alpha=int(np.sum(far & cu["alpha"])), vz=int(np.sum(far & cu["vz"])), z=int(np.sum(far & cu["z"])),
                                   wedge=int(np.sum(far & cu["wedge"])), wedge_z=int(np.sum(far & cu["wedge"] & cu["z"])),
                                   wedge_z_alpha=int(np.sum(far & cu["wedge"] & cu["z"] & cu["alpha"])), all=int(np.sum(far & dnr)))
    for lim in (22.0, 27.5):
        mm_ = dnr & (Ra > lim) & (Ra <= (27.5 if lim == 22.0 else 1e9))
    mm = dnr & (Ra > 27.5)
    P("   the disc-cut stars beyond 27.5 kpc, one by one: R, z, sigma_plx/plx")
    lst = sorted(zip(Ra[mm], za[mm], frac[mm]))
    for r_, z_, f_ in lst: P(f"     R {r_:6.2f}  z {z_:+6.2f}  sigma_plx/plx {f_:.3f}")
    SB["disc_beyond_27p5"] = [dict(R=float(a), z=float(b), frac_err=float(c)) for a, b, c in lst]
    J["beyond_27p5"] = SB
    J["variants"] = RES; J["random"] = dict(R=L(Rb), N=Nb.tolist(), hw_held_pct=L(rnd_held), hw_refit_pct=L(rnd_refit), hw_frozen_pct=L(rnd_frozen))
    J["diag_curve"] = dict(R=L(Rb), V=L(Vb), h=float(dg["h"]), h_boot=L(hb)); J["frozen_curve"] = dict(R=L(fz["R"]), V=L(fz["vc"]))
    J["primary_terms"] = groups_primary; J["info_terms"] = groups_info
    tt = time.time() - t_all
    P(f"\nwall time {tt / 60:.1f} min (frozen run with bootstrap {t_full_boot:.0f} s, diagnostic {t_diag:.0f} s, "
      f"{sum(1 for v in RES.values() if v.get('kind') == 'full rerun')} full reruns, {sum(1 for v in RES.values() if v.get('kind') == 'estimator-only')} estimator-only; "
      f"variant time {sum(v['run_s'] for v in RES.values()):.0f} s)")
    J["wall_s"] = tt
    finish(J)
    return 0


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if hasattr(o, "tolist"): return clean(o.tolist())
    if isinstance(o, float) and not math.isfinite(o): return None if math.isnan(o) else ("inf" if o > 0 else "-inf")
    return o


def finish(J):
    J = clean(J)
    tag = "mwd1_budget" + ("_quick" if QUICK else "")
    json.dump(J, open(os.path.join(HERE, tag + ".json"), "w"), indent=1, allow_nan=False)
    open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    sys.exit(main())
