#!/usr/bin/env python3
"""MWD1: why G1 fails (INFORMATION ONLY, written after the frozen G1 read FAIL; changes no gate and no word).

G1 (criteria 6) read the median of (DR4 corrected parallax x Zhang distance) = 1.038 on stars with corrected
parallax / error > 10, outside [0.97, 1.03]. This asks whether that is a scale error (constant ratio) or a parallax
zero-point offset (a constant difference in micro-arcsec, so the ratio grows as 1 / parallax). It reads the
cross-match file only (no velocity column exists in it).
"""
import importlib.util, os, sys, types
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mwd1_run", os.path.join(HERE, "mwd1_run.py"))
M = importlib.util.module_from_spec(spec); argv = sys.argv; sys.argv = [argv[0]]; spec.loader.exec_module(M); sys.argv = argv


def main():
    P = M.Log("g1_info"); M.header(P, "G1 diagnosis (INFORMATION ONLY, after the frozen G1 read FAIL; no word changes)")
    a = types.SimpleNamespace(work_dir=os.path.join(M.EXT, "mwd1_work"))
    X, p = M.load_xmatch(a); P(f"input {M.tagf(p)}")
    T, seq = M.sample_from_xmatch(X)
    w4, e4, tpb, wz = T["parallax"], T["parallax_error"], T["tentative_parallax_bias"], T["z_w"]
    corr = w4 - tpb
    with np.errstate(divide="ignore", invalid="ignore"):
        m = np.isfinite(corr) & np.isfinite(e4) & (corr / e4 > M.G1_SNR)
    P(f"G1's stars (corrected parallax / error > {M.G1_SNR}): {int(m.sum())}")
    tb = tpb[m] * 1e3
    P(f"tentative_parallax_bias on them: median {np.median(tb):+.1f} uas (16/84 % {np.percentile(tb, 16):+.1f} / {np.percentile(tb, 84):+.1f}); subtracting it moves the parallax by {-np.median(tb):+.1f} uas")
    r_c = corr[m] / wz[m]; r_raw = w4[m] / wz[m]; r_add = (w4[m] + tpb[m]) / wz[m]
    P(f"median ratio DR4 / Zhang parallax: corrected (G1 as frozen) {np.median(r_c):.4f}; uncorrected {np.median(r_raw):.4f}; bias added instead {np.median(r_add):.4f}")
    d = (corr[m] - wz[m]) * 1e3
    P(f"median difference corrected DR4 - Zhang parallax: {np.median(d):+.1f} uas (uncorrected {np.median((w4[m] - wz[m]) * 1e3):+.1f} uas)")
    P("by Zhang parallax (a scale error gives a flat ratio; a zero-point offset gives a flat difference):")
    edges = [0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.5, 5.0, 100.0]
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (wz[m] >= lo) & (wz[m] < hi)
        if k.sum() < 100:
            continue
        rr = dict(w_lo=lo, w_hi=hi, n=int(k.sum()), wz_med=float(np.median(wz[m][k])), ratio=float(np.median(r_c[k])), diff_uas=float(np.median(d[k])),
                  diff_raw_uas=float(np.median((w4[m][k] - wz[m][k]) * 1e3)), bias_uas=float(np.median(tb[k])))
        rows.append(rr)
        P(f"  w_Z [{lo:5.2f},{hi:6.2f}) mas  n {rr['n']:8d}  ratio {rr['ratio']:.4f}  diff corrected {rr['diff_uas']:+6.1f} uas  uncorrected {rr['diff_raw_uas']:+6.1f} uas  bias {rr['bias_uas']:+6.1f} uas")
    P("same Zhang-parallax bins WITHOUT G1's cut on DR4 S/N (a cut on the DR4 parallax keeps stars that scattered high where"
      " the parallax is near the cut; the median difference of an uncut set is not biased that way):")
    ok = np.isfinite(corr) & np.isfinite(e4)
    rows_all = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = ok & (wz >= lo) & (wz < hi)
        if k.sum() < 100:
            continue
        dd = (corr[k] - wz[k]) * 1e3
        ra = dict(w_lo=lo, w_hi=hi, n=int(k.sum()), diff_uas=float(np.median(dd)), ratio=float(np.median(corr[k] / wz[k])),
                  frac_passing_g1_cut=float(np.mean(corr[k] / e4[k] > M.G1_SNR)))
        rows_all.append(ra)
        P(f"  w_Z [{lo:5.2f},{hi:6.2f}) mas  n {ra['n']:8d}  ratio {ra['ratio']:.4f}  diff corrected {ra['diff_uas']:+6.1f} uas  share passing G1's S/N cut {ra['frac_passing_g1_cut']:.3f}")
    kk = ok & (wz > 0)
    P(f"  all {int(kk.sum())} sample stars, no S/N cut: median ratio {np.median(corr[kk] / wz[kk]):.4f}; median difference {np.median((corr[kk] - wz[kk]) * 1e3):+.1f} uas")
    # straight line through the binned medians: diff = (a - 1) x w_Z + b, x = each bin's median w_Z
    xs = np.array([r["wz_med"] for r in rows]); ys = np.array([r["diff_uas"] for r in rows])
    sl, b = np.polyfit(xs * 1e3, ys, 1)
    P(f"straight line through the binned medians, corrected DR4 = a x w_Z + b: a {1 + sl:.4f}, b {b:+.1f} uas (a reading, not a fit with errors)")
    G = T["g"][m]
    if True:
        P("by G magnitude:")
        for lo, hi in ((6, 9), (9, 10), (10, 11), (11, 12), (12, 13), (13, 14), (14, 16)):
            k = (G >= lo) & (G < hi)
            if k.sum() >= 100:
                P(f"  G [{lo},{hi})  n {int(k.sum()):8d}  ratio {np.median(r_c[k]):.4f}  diff corrected {np.median(d[k]):+6.1f} uas  bias {np.median(tb[k]):+6.1f} uas")
    P("Reading: Zhang+23 add a constant 17 uas to DR3 parallaxes (products/PRODUCTS_SCAN.md); DR4's tentative_parallax_bias is a"
      " position-, colour- and magnitude-dependent zero point. A flat difference across parallax bins points at a zero-point"
      " mismatch between the two, not at a scale error in Zhang's spectrophotometry. INFORMATION ONLY: G1's frozen word stands.")
    P.write(dict(n=int(m.sum()), median_ratio_corrected=float(np.median(r_c)), median_ratio_uncorrected=float(np.median(r_raw)),
                 median_ratio_bias_added=float(np.median(r_add)), median_diff_uas=float(np.median(d)), bins=rows,
                 line_a=float(1 + sl), line_b_uas=float(b), bins_no_snr_cut=rows_all,
                 all_no_cut_ratio=float(np.median(corr[kk] / wz[kk])), all_no_cut_diff_uas=float(np.median((corr[kk] - wz[kk]) * 1e3))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
