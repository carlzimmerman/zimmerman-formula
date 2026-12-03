#!/usr/bin/env python3
"""DR4FR1 r_b by magnitude class and the r_b side of the impact (FROZEN_CRITERIA.md sections 7 and 8).
Sample U: DR4SR1's sr1_skies imported (it imports DR4SX1's sx1_run; never edited), main-sky seeds of DR4SX1 (SEED0X + k, tag 77,
H0 index 0) so the 'all' Newton reference reproduces DR4SX1's.  Sample V: DR4UX1's ux1_run imported (it replaces sx1_run's
conditioning function in memory by the shell window; main() never called), DR4UX1's main seeds.  H0 only, 64 skies, subsets =
this lane's classes.  POST HOC, information only.
  FR1_WORK=<work dir> caffeinate -i nice -n 17 python3 -I -B fr1_rb.py U|V
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import fr1_common as C  # noqa: E402

ROOT = C.ROOT
SAMPLE = sys.argv[1]
if SAMPLE == "U":
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SR1_slight_rise_templates"))
    import sr1_skies as SK  # noqa: E402
    SR = SK.SR
    SEEDS = [SR.SEED0X + k for k in range(64)]
    EXT = SR.EXT
else:
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation"))
    import ux1_run as UX  # noqa: E402  (module level: SR.cut_ok -> shell window, SR.boost_add wrapped)
    SK, SR = UX.SK, UX.SK.SR
    SEEDS = [UX.SEED_MAIN + k for k in range(64)]
    EXT = UX.SEXT
wbp, dp8, nz, CM = SR.wbp, SR.dp8, SR.nz, SR.CM
CLOSE, MID = list(range(0, 5)), list(range(5, 12))
SUBN = ("all", "STRADDLE", "SAME", "X13", "notX13")


def wpool(d, s, idx):
    d, s = np.asarray(d, float)[idx], np.asarray(s, float)[idx]
    ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    return float(np.sum(d[ok] * w) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def main():
    t0 = time.time()
    L = []
    P = lambda s_="": (print(s_, flush=True), L.append(s_))
    P(f"DR4FR1 r_b by magnitude class, sample {SAMPLE} (POST HOC, information only). " + C.HDR)
    cat = C.cat_path(SAMPLE)
    rows = list(csv.DictReader(open(cat)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    _, vt_d, _ = wbp.ingest_csv(cat)
    s_d = c["sep_kAU"]
    # classes and signed differences (same row order)
    cc, st = C.load_sample(SAMPLE)
    assert np.array_equal(cc["source_id1"], sid1)
    D = C.signed(cc, st)
    M = C.classes(D["gB"], D["gF"])
    subsets = {sn: (np.ones(n, bool) if sn == "all" else M[sn]) for sn in SUBN}
    GL = SR.GL
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])])
    GL["modmed_I"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_I[:-1], SR.EDGES_I[1:])])
    GL["subsets"] = subsets
    SK.SUBS = SUBN
    # stars for the mocks (as sr1_skies.main / ux1_run.main)
    S = np.load(os.path.join(EXT, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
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
    ck = os.path.join(C.WORK, f"fr1_skies_{SAMPLE}.npz")
    if os.path.exists(ck):
        z = np.load(ck); sky = {sn: z[sn] for sn in SUBN}
        P("  skies kept from checkpoint")
    else:
        t1 = time.time()
        out = SK.run_skies(["H0"], SEEDS, 77, lambda h: 0)
        sky = {sn: out[sn]["H0"] for sn in SUBN}
        np.savez(ck, **sky)
        P(f"  64 Newton skies with the class subsets ({time.time() - t1:.0f} s)")
    RES = {"sample": SAMPLE, "n": n, "classes_n": {sn: int(m.sum()) for sn, m in subsets.items()}}
    Nm = {sn: np.nanmean(sky[sn], 0) for sn in SUBN}
    Nsd = {sn: np.nanstd(sky[sn], 0, ddof=1) for sn in SUBN}
    # reproduce the earlier lane's 'all' Newton reference
    if SAMPLE == "U":
        sx = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/sx1_results.json")))
        ref = np.array(sx["measured"]["all"]["rb"], float) - np.array(sx["words_data"]["Delta"], float)
    else:
        ux = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation/ux1_results.json")))
        ref = np.array(ux["Newton"]["mean"], float)
    if ref is not None:
        kk = float(np.nanmax(np.abs(Nm["all"] - ref)))
        P(f"  K2 'all' Newton reference vs the earlier lane's: max |diff| {kk:.2e}")
        RES["K2"] = kk
    P(f"\n[r_b by class, sample {SAMPLE}] Delta = measured - Newton (64 skies); close 0.3-2 kAU, wide 2-30 kAU pools")
    meas = {}
    for sn in SUBN:
        m = subsets[sn]
        rb, sb, cnt = SR.sepbins_subset(s_d[m], vt_d[m], SR.EDGES_W)
        Dl = rb - Nm[sn]; sg = np.sqrt(sb ** 2 + Nsd[sn] ** 2 / 64)
        pc, pm_, pall = wpool(Dl, sg, CLOSE), wpool(Dl, sg, MID), wpool(Dl, sg, CLOSE + MID)
        meas[sn] = dict(rb=rb.tolist(), sig=sb.tolist(), cnt=cnt.tolist(), newton=Nm[sn].tolist(), Delta=Dl.tolist(), sigma=sg.tolist(),
                        close=pc, wide=pm_, flat=pall, rise=(pm_[0] - pc[0], math.hypot(pm_[1], pc[1])))
        P(f"  {sn:9s} n {int(m.sum()):6d} | close {pc[0]:+.4f} +- {pc[1]:.4f} | wide {pm_[0]:+.4f} +- {pm_[1]:.4f} | "
          f"0.3-30 {pall[0]:+.4f} +- {pall[1]:.4f} | rise {pm_[0] - pc[0]:+.4f} +- {math.hypot(pm_[1], pc[1]):.4f}")
        P("      per bin Delta: " + " ".join(f"{x:+.3f}" for x in Dl[:12]))
    for a_, b_ in (("STRADDLE", "SAME"), ("X13", "notX13")):
        for pl in ("close", "wide", "flat"):
            x, y = meas[a_][pl], meas[b_][pl]
            z = (x[0] - y[0]) / math.hypot(x[1], y[1])
            P(f"  {a_} - {b_} {pl:5s}: {x[0] - y[0]:+.4f} +- {math.hypot(x[1], y[1]):.4f} (z {z:+.2f})")
            RES[f"diff_{a_}_{b_}_{pl}"] = [x[0] - y[0], math.hypot(x[1], y[1]), z]
    RES["by_class"] = meas
    # ---- impact (r_b side): the fitted X13 term (combined) removed from X13 pairs
    fit = json.load(open(os.path.join(HERE, "fr1_fit.json")))
    om = np.array(fit["omega_X13_UV"], float)
    fa, fd = C.field(D["ra"], D["dec"], om)
    on = M["X13"]
    ca, cd = D["raw_a"] - on * fa, D["raw_d"] - on * fd
    v_new = C.K474 * np.hypot(ca, cd) * D["d"] / 1000
    ratio = v_new / cc["v_perp_kms"]
    vt_c = vt_d * ratio
    rb0, sb0, _ = SR.sepbins_subset(s_d, vt_d, SR.EDGES_W)
    rb1, sb1, _ = SR.sepbins_subset(s_d, vt_c, SR.EDGES_W)
    sg = np.sqrt(sb0 ** 2 + Nsd["all"] ** 2 / 64)
    D0, D1 = rb0 - Nm["all"], rb1 - Nm["all"]
    imp = {}
    for pl, idx in (("close", CLOSE), ("wide", MID), ("flat", CLOSE + MID)):
        imp[pl] = [wpool(D0, sg, idx)[0], wpool(D1, sg, idx)[0], wpool(D0, sg, idx)[1]]
    imp["rise"] = [imp["wide"][0] - imp["close"][0], imp["wide"][1] - imp["close"][1]]
    imp["median_abs_dv_kms_X13"] = float(np.median(np.abs(v_new - cc["v_perp_kms"])[on]))
    RES["impact"] = dict(omega=om.tolist(), pools=imp, Delta0=D0.tolist(), Delta1=D1.tolist(), sigma=sg.tolist())
    P(f"\n[impact, r_b side] omega_X13 (combined) = ({om[0]:+.4f}, {om[1]:+.4f}, {om[2]:+.4f}) mas/yr removed from {int(on.sum()):,d} X13 pairs; "
      f"median |dv| {imp['median_abs_dv_kms_X13']:.4f} km/s")
    for pl in ("close", "wide", "flat"):
        a0, a1, e = imp[pl]
        P(f"  {pl:5s}: {a0:+.4f} -> {a1:+.4f} (+- {e:.4f}); share removed {1 - a1 / a0 if a0 else float('nan'):+.3f}")
    P(f"  rise : {imp['rise'][0]:+.4f} -> {imp['rise'][1]:+.4f}")
    P(f"done in {time.time() - t0:.0f} s. " + C.HDR)
    json.dump(RES, open(os.path.join(HERE, f"fr1_rb_{SAMPLE}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"fr1_rb_{SAMPLE}.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
