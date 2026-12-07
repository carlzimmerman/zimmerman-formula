#!/usr/bin/env python3
"""DR4RVV2 scorer (registration FROZEN_CRITERIA.md, origin 12d1b6ddc5): DR4RVV1's scorer with sections 2 to 5 of the
registration and nothing else changed. Imports DR4RVV1's library and scorer read-only; writes only into this folder.

Section 2 (per star): R1 (G_RVS >= 13.5, < 4.0 or not finite: NOT EVALUABLE), R2 (the bit-9 majority rule makes a star
ACTIVE only below 13.0; at 13.0-13.5 NOT EVALUABLE), R3 (calibration: eight 1-mag bins 4-12 as DR4RVV1; six 0.25-mag bins
12.0-13.5, pooled from the faint end with the brighter neighbour under 100 calibrating stars; a 1-mag bin under 10 keeps
f = 1). Section 3: lists Q2 (QUIET: both stars PASS) and Q1 (no FAIL star, at least one PASS; "one-star screen").
Section 4: K0, K1, C1, C2b, C2, C3, C4 (score stage), M1, T-list. Section 5: power per list, the mock veto testing only
stars whose data status is PASS or FAIL.

    python3 -I -B rvv2_score.py EPOCH_DIR --calibrate     -> calibration.json (commit it)
    python3 -I -B rvv2_score.py EPOCH_DIR --counts        -> counts.json / counts.out (commit; the coordinating session checks)
    python3 -I -B rvv2_score.py EPOCH_DIR --score         (built separately, after the counts check; runs once)
    --test OUTDIR   skips the git guards and K0's exact match, writes only under this folder's work/ (mock epochs only)
Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
RVV1 = os.path.abspath(os.path.join(HERE, "..", "..", "closure_2026_12_05", "DR4RVV1_epoch_rv_stability_veto_prereg"))
sys.path.insert(0, RVV1)
import argparse, csv, io, json, math, subprocess, time
import numpy as np
from scipy import stats
import rvv1_lib as R                                       # read only
import rvv1_score as V1                                    # read only

L = R.L
NSKY = V1.NSKY
HYP_SEED = V1.HYP_SEED
WORK = os.path.join(HERE, "work")
CRITERIA2 = "12d1b6ddc5"
K0_EXPECT = dict(QUIET=1735, ACTIVE=2979, NE=2702, C2=0.2909, C2_n=3259, FAIL=3434, evaluable=10519)
M1_SEED, M1_N, M1_P_D, M1_K = 20261207300, 500, 100.0, 5.0
C2_LINE, C2B_MIN, POOL_MIN, BIN1_MIN = 0.25, 50, 100, 10
MOCK_SINGLE_RATE = 0.013                                    # carried from DR4RVV1's forecast (C2 mock line 0.02)


def git_ok(args):
    return subprocess.run(["git"] + args, cwd=R.ROOT, capture_output=True).returncode == 0


def guard(stage, outdir, test):
    if test:
        return
    assert git_ok(["cat-file", "-e", CRITERIA2 + "^{commit}"]), "DR4RVV2 criteria commit missing: refusing"
    if stage in ("counts", "score"):
        cal = os.path.relpath(os.path.join(outdir, "calibration.json"), R.ROOT)
        assert git_ok(["ls-files", "--error-unmatch", cal]) and git_ok(["diff", "--quiet", "HEAD", "--", cal]), \
            "calibration.json not committed (or changed since): refusing"
    if stage == "score":
        raise SystemExit("--score is built after the counts check (registration section 7): refusing")


# ---------------------------------------------------------------- section 2: the per-star rule
def star_status2(ids, per, srcv, dl, f, grvs, r1=True, r2=True):
    """DR4RVV1's star_status (section 2 with D2, D3, D5) plus R1 and R2. Returns status, chi2_raw, dof, why."""
    n2 = len(ids)
    status = np.full(n2, "NE", dtype=object)
    chi2 = np.full(n2, np.nan); dof = np.full(n2, np.nan)
    why = []
    for j, s in enumerate(ids):
        s = int(s)
        g = float(grvs[j])
        if r1 and not (np.isfinite(g) and 4.0 <= g < 13.5):
            why.append("R1"); continue
        if s in srcv and srcv[s][0] == 0:
            status[j] = "FAIL" if srcv[s][1] else "NE"
            why.append("source-invalid"); continue
        rows = per.get(s, [])
        if not rows:
            why.append("no-epochs"); continue
        a = np.array(rows, float)
        valid = a[:, 3] == 1
        r = R.star_test(a[valid, 0], a[valid, 1], a[valid, 2], f=f[j], double=(s in dl),
                        n_invalid_scatter=int(((~valid) & (a[:, 4] == 1)).sum()), n_all=len(a))
        if r2 and r.get("why") == "invalid-scatter" and 13.0 <= g < 13.5:
            why.append("R2"); continue
        status[j] = r["status"]
        if r["status"] != "NE" and np.isfinite(r["chi2"]):
            chi2[j] = r["chi2_raw"]; dof[j] = max(r["n"] - 1, 1)
        why.append(r.get("why", ""))
    return status, chi2, dof, why


def cal_bin(chi2, dof):
    """C1's formula, exactly as rvv1_lib.calibrate forms it for one bin."""
    ratio = np.median(chi2 / dof) / np.median(stats.chi2.median(dof) / dof)
    return float(math.sqrt(max(ratio, 1e-6)))


def calibrate2(chi2, dof, grvs):
    """R3: eight 1-mag bins 4-12 (under 10 stars: f = 1), six 0.25-mag bins 12.0-13.5 pooled from the faint end with the
    brighter neighbour while under 100 calibrating stars (the 12.0-12.25 bin is never pooled into the 1-mag bins)."""
    chi2, dof, grvs = (np.asarray(x, float) for x in (chi2, dof, grvs))
    out = []
    for lo in np.arange(4.0, 12.0, 1.0):
        m = (grvs >= lo) & (grvs < lo + 1)
        out.append([float(lo), float(lo + 1), cal_bin(chi2[m], dof[m]) if m.sum() >= BIN1_MIN else 1.0, int(m.sum())])
    q = [[12.0 + 0.25 * i, 12.25 + 0.25 * i] for i in range(6)]
    cnt = lambda b: int(((grvs >= b[0]) & (grvs < b[1])).sum())
    i = len(q) - 1
    pooled = []
    while i > 0:                                         # from the faint end; a merged bin is checked again next
        if cnt(q[i]) < POOL_MIN:
            pooled.append([q[i - 1][0], q[i - 1][1], q[i][0], q[i][1]])
            q[i - 1] = [q[i - 1][0], q[i][1]]; del q[i]
        i -= 1
    for lo, hi in q:
        m = (grvs >= lo) & (grvs < hi)
        out.append([float(lo), float(hi), cal_bin(chi2[m], dof[m]) if m.sum() >= 1 else 1.0, int(m.sum())])
    return out, pooled


def clean_mask(st, status, ev=None):
    from astropy.io import fits
    mult = np.asarray(fits.open(os.path.join(L.EXT, "nss_ids", "nss_multiplicity_ids.fits"))[1].data["source_id"], np.int64)
    inm = np.isin(st["source_id"], mult)
    ev = (status != "NE") if ev is None else ev
    return ev & ~inm & (st["ruwe"] < np.quantile(st["ruwe"], 1 / 3)), inm


def q1_mask(s1, s2):
    s1, s2 = np.asarray(s1), np.asarray(s2)
    return (s1 != "FAIL") & (s2 != "FAIL") & ((s1 == "PASS") | (s2 == "PASS"))


# ---------------------------------------------------------------- stages
def statuses_for(S, ep, cal, r1=True, r2=True):
    st = S["st"]
    f = R.f_of(cal, st["grvs"])
    return star_status2(st["source_id"], ep[0], ep[1], ep[2], f, st["grvs"], r1, r2)


def stage_calibrate(S, ep, outdir, test=False):
    st = S["st"]
    status, chi2, dof, why = star_status2(st["source_id"], ep[0], ep[1], ep[2], np.ones(2 * S["n"]), st["grvs"])
    ok = np.isfinite(chi2)
    cal, pooled = calibrate2(chi2[ok], dof[ok], st["grvs"][ok])
    v1 = json.load(open(os.path.join(RVV1, "calibration.json")))["bins"]
    k1 = max(abs(a[2] - b[2]) for a, b in zip(cal[:8], v1[:8]))
    out = dict(note="C1 label-blind calibration under R1-R3 (no pair velocity read). " + R.HDR, bins=cal, pooled=pooled,
               n_stars=int(ok.sum()), K1=dict(max_abs_diff_below_12=k1, status="PASS" if k1 <= 1e-9 else (
                   "NOT CHECKED (test mode)" if test else "FAIL")))
    L.jdump(out, os.path.join(outdir, "calibration.json"))
    print("calibration: " + "; ".join(f"G_RVS {a:.2f}-{b:.2f}: f {c:.4f} (n {d})" for a, b, c, d in cal), flush=True)
    print(f"pooled: {pooled}; K1 max |f - f_DR4RVV1| below 12: {k1:.3g} -> {out['K1']['status']}", flush=True)
    if out["K1"]["status"] == "FAIL":
        raise SystemExit("K1 FAILS: stop")


def k0_check(S, ep, test):
    """K0: R1, R2 and R3 off -> DR4RVV1's counts exactly."""
    st, n = S["st"], S["n"]
    status0, chi2, dof, _ = star_status2(st["source_id"], ep[0], ep[1], ep[2], np.ones(2 * n), st["grvs"], False, False)
    ok = np.isfinite(chi2)
    cal0 = R.calibrate(chi2[ok], dof[ok], st["grvs"][ok])
    status, _, _, _ = statuses_for(S, ep, cal0, False, False)
    lab = R.pair_labels(status[:n], status[n:])
    clean, _ = clean_mask(st, status)
    got = dict(QUIET=int((lab == "QUIET").sum()), ACTIVE=int((lab == "ACTIVE").sum()), NE=int((lab == "NE").sum()),
               C2=round(float(np.mean(status[clean] == "FAIL")), 4), C2_n=int(clean.sum()),
               FAIL=int((status == "FAIL").sum()), evaluable=int((status != "NE").sum()))
    match = got == K0_EXPECT
    return dict(got=got, expected=K0_EXPECT, status="PASS" if match else ("NOT CHECKED (test mode)" if test else "FAIL"))


def m1_check(S, ep, cal, status):
    """M1: planted companions on the real cadence of a seeded random 500 PASS stars."""
    st = S["st"]
    f = R.f_of(cal, st["grvs"])
    per, srcv, dl = ep[0], ep[1], ep[2]
    rng = np.random.default_rng(M1_SEED)
    pas = np.flatnonzero(status == "PASS")
    pick = np.sort(rng.choice(pas, size=min(M1_N, len(pas)), replace=False))
    phase = rng.uniform(0, 2 * np.pi, len(pick))
    P = M1_P_D / 365.25
    turned, unchanged = 0, 0
    for k, j in enumerate(pick):
        s = int(st["source_id"][j])
        a = np.array(per[s], float); valid = a[:, 3] == 1
        t, v, e = a[valid, 0], a[valid, 1], a[valid, 2]
        nis = int(((~valid) & (a[:, 4] == 1)).sum())
        K = M1_K * float(np.median(f[j] * e))
        r = R.star_test(t, v + K * np.sin(2 * np.pi * t / P + phase[k]), e, f=f[j], double=(s in dl),
                        n_invalid_scatter=nis, n_all=len(a))
        turned += r["status"] == "FAIL"
        r0 = R.star_test(t, v, e, f=f[j], double=(s in dl), n_invalid_scatter=nis, n_all=len(a))
        unchanged += r0["status"] == "PASS"
    frac = turned / max(len(pick), 1)
    return dict(n=int(len(pick)), turned_fail=int(turned), share=float(frac), K0_unchanged=int(unchanged),
                status="PASS" if (frac >= 0.90 and unchanged == len(pick)) else "FAIL")


def mock_predictions2(S, ep, cal, list_idx, data_status, nsky, seed0):
    """DR4RVV1's mock_predictions with two changes (registration section 5 and R3): the mock veto tests only stars
    whose data status is PASS or FAIL, and uses this registration's calibration."""
    import rvv1_forecast as FC
    sf = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))["sf_dr4"]
    pool = L.load_pool(); mods = L.models()
    per = ep[0]
    st, n = S["st"], S["n"]
    testable = np.isin(data_status, ["PASS", "FAIL"])
    out = {}
    for h in ("P0", "PDR4", "TRc", "TRa"):
        sk = []
        for k in range(nsky):
            pop, tmpl = FC.hyp_def(h, sf)
            seed = seed0 + 1000 * FC.HYPS[h] + k
            txt, ki, _, _ = L.run_sky(S, pool, pop, seed, tmpl)
            sky = FC.LAST[0]
            rdr = list(csv.reader(io.StringIO(txt))); header, rows = rdr[0], rdr[1:]
            sel = np.isin(ki, list_idx)
            if pop is not None:
                cs = L.cat_star(*sky.cs)
                rng = np.random.default_rng([seed, 41])
                stat = np.full(2 * n, "PASS", dtype=object)
                for j in np.flatnonzero(cs["has"]):
                    s = int(st["source_id"][j])
                    if s not in per or not testable[j]:
                        continue
                    a = np.array(per[s], float); a = a[a[:, 3] == 1]
                    if len(a) == 0:
                        continue
                    fj = R.f_of(cal, st["grvs"][j:j + 1])[0]
                    v = a[:, 2] * fj * rng.standard_normal(len(a)) + R.rv_curve(
                        {kk[3:]: cs[kk] for kk in cs if kk.startswith("el_")}, j, a[:, 0] - a[:, 0].min())
                    stat[j] = R.star_test(a[:, 0], v, a[:, 2], f=fj)["status"]
                lab = R.pair_labels(stat[:n][ki], stat[n:][ki])
                sel &= lab != "ACTIVE"
            fit = FC.fit_rows(header, rows, sel, mods, np.random.default_rng([seed, 42]))
            gm = None
            if sel.sum() >= 200:
                tbl = {c: np.array([float(r[i]) for r in rows]) for i, c in enumerate(header) if c in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun")}
                Mt = tbl["M1_msun"] + tbl["M2_msun"]
                vt = tbl["v_perp_kms"] * 1e3 / np.sqrt(L.G * Mt * L.MSUN / (tbl["sep_kAU"] * L.KAU))
                rmax = np.maximum(st["ruwe"][:n], st["ruwe"][n:])[ki]
                gm = L.group_medians(tbl["sep_kAU"][sel], Mt[sel], rmax[sel], vt[sel], S["edges"])
            sk.append(dict(fit=fit, grp=gm, n=int(sel.sum())))
        out[h] = sk
    return out


def power_of(pred):
    pw = {}
    for f, hb in (("canonical", "TRc"), ("alt", "TRa")):
        if not pred:
            pw[f] = dict(S=float("nan"), word_if_low="NO POWER"); continue
        gN = np.array([x["fit"][f]["g"] for x in pred["PDR4"] if "canonical" in x["fit"]])
        gB = np.array([x["fit"][f]["g"] for x in pred[hb] if "canonical" in x["fit"]])
        g0 = np.array([x["fit"][f]["g"] for x in pred["P0"] if "canonical" in x["fit"]])
        Sx = (gB.mean() - gN.mean()) / gN.std(ddof=1) if len(gN) > 2 and len(gB) > 2 else float("nan")
        pw[f] = dict(mu_N=float(gN.mean()), sd_N=float(gN.std(ddof=1)), mu_B=float(gB.mean()), sd_B=float(gB.std(ddof=1)),
                     S=float(Sx), P0_mean=float(g0.mean()) if len(g0) else float("nan"),
                     T_list="PASS" if len(g0) and 0.95 <= g0.mean() <= 1.05 else "FAIL")
    return pw


def by_half_mag(status, grvs, mask):
    out = []
    for lo in np.arange(4.0, 14.0, 0.5):
        m = mask & (grvs >= lo) & (grvs < lo + 0.5)
        out.append(dict(grvs=[float(lo), float(lo + 0.5)], FAIL=int((m & (status == "FAIL")).sum()),
                        PASS=int((m & (status == "PASS")).sum()), NE=int((m & (status == "NE")).sum())))
    return out


def stage_counts(S, ep, outdir, nsky, test):
    st, n = S["st"], S["n"]
    out = dict(note="counts, controls and power BEFORE any pair velocity of a list. " + R.HDR)
    out["K0"] = k0_check(S, ep, test)
    print(f"K0: {out['K0']}", flush=True)
    if out["K0"]["status"] == "FAIL":
        L.jdump(out, os.path.join(outdir, "counts.json")); raise SystemExit("K0 FAILS: stop")
    C = json.load(open(os.path.join(outdir, "calibration.json")))
    cal = C["bins"]
    out["K1"] = C["K1"]
    if C["K1"]["status"] == "FAIL":
        raise SystemExit("K1 FAILS: stop")
    status, _, _, why = statuses_for(S, ep, cal)
    g = st["grvs"]
    # C2b: per-bin false alarms, one pass
    clean, inm = clean_mask(st, status)
    pruned = []
    for lo in np.arange(4.0, 13.5, 0.5):
        b = (g >= lo) & (g < lo + 0.5)
        cb = clean & b
        if cb.sum() >= C2B_MIN:
            rate = float(np.mean(status[cb] == "FAIL"))
            if rate > C2_LINE:
                pruned.append(dict(grvs=[float(lo), float(lo + 0.5)], clean_n=int(cb.sum()), clean_fail_rate=rate,
                                   stars_made_NE=int((b & (status != "NE")).sum())))
                status = np.where(b, "NE", status)
    out["C2b_pruned"] = pruned
    clean, inm = clean_mask(st, status)
    c2 = float(np.mean(status[clean] == "FAIL")) if clean.any() else float("nan")
    out["C2"] = dict(fail_rate_clean=c2, n=int(clean.sum()), mock_single_rate=MOCK_SINGLE_RATE,
                     status="PASS" if (c2 <= C2_LINE and MOCK_SINGLE_RATE <= 0.02) else "FAIL")
    ev = status != "NE"
    pm, po = ev & inm, ev & ~inm
    if pm.sum() < 30:
        out["C3"] = dict(status="NOT EVALUABLE", n_mult=int(pm.sum()))
    else:
        r1, r2 = np.mean(status[pm] == "FAIL"), np.mean(status[po] == "FAIL")
        se = math.sqrt(r1 * (1 - r1) / pm.sum() + r2 * (1 - r2) / po.sum())
        out["C3"] = dict(rate_mult=float(r1), rate_rest=float(r2), z=float((r1 - r2) / se) if se > 0 else float("nan"),
                         status="PASS" if (se > 0 and (r1 - r2) / se > 2) else "FAIL", n_mult=int(pm.sum()))
    out["M1"] = m1_check(S, ep, cal, status)
    lab = R.pair_labels(status[:n], status[n:])
    q1 = q1_mask(status[:n], status[n:])
    c = S["c"]
    gf = np.maximum(g[:n], g[n:])
    Mt = c["M1_msun"] + c["M2_msun"]
    rmax = np.maximum(st["ruwe"][:n], st["ruwe"][n:])
    out["counts"] = {x: int((lab == x).sum()) for x in ("QUIET", "ACTIVE", "NE")}
    out["counts"]["Q1"] = int(q1.sum())
    out["makeup"] = {}
    for x, m in (("Q2", lab == "QUIET"), ("Q1", q1), ("ACTIVE", lab == "ACTIVE"), ("NE", lab == "NE")):
        out["makeup"][x] = dict(fainter_grvs_median=float(np.nanmedian(gf[m])) if m.any() else None,
                                Mt_median=float(np.median(Mt[m])) if m.any() else None,
                                share_light_half=float(np.mean(Mt[m] < S["edges"]["Mt_median"])) if m.any() else None,
                                share_top_ruwe_third=float(np.mean(rmax[m] >= S["edges"]["ruwe_terciles"][1])) if m.any() else None)
    out["by_half_mag"] = dict(all=by_half_mag(status, g, np.ones(2 * n, bool)), clean=by_half_mag(status, g, clean))
    out["stars"] = dict(evaluable=int(ev.sum()), FAIL=int((status == "FAIL").sum()), PASS=int((status == "PASS").sum()),
                        NE=int((status == "NE").sum()), R1=int(sum(1 for w in why if w == "R1")),
                        R2=int(sum(1 for w in why if w == "R2")))
    out["power"], out["pred"] = {}, {}
    for name, m in (("Q2", lab == "QUIET"), ("Q1", q1)):
        idx = np.flatnonzero(m)
        pred = mock_predictions2(S, ep, cal, idx, status, nsky, HYP_SEED) if len(idx) >= 200 else {}
        out["pred"][name] = pred
        out["power"][name] = power_of(pred)
    out["labels"] = lab.tolist()
    out["q1"] = q1.astype(int).tolist()
    out["star_status"] = status.tolist()
    L.jdump(out, os.path.join(outdir, "counts.json"))
    txt = [f"K0: {out['K0']}", f"K1: {out['K1']}", f"C2b pruned: {pruned}", f"C2: {out['C2']}", f"C3: {out['C3']}",
           f"M1: {out['M1']}", f"stars: {out['stars']}", f"counts (Q2 = QUIET; Q1 = one-star screen): {out['counts']}",
           f"make-up: {out['makeup']}", f"power and T-list: {out['power']}",
           "by 0.5-mag bin, all stars (FAIL / PASS / NE): " + "; ".join(
               f"{b['grvs'][0]:.1f}-{b['grvs'][1]:.1f} {b['FAIL']}/{b['PASS']}/{b['NE']}" for b in out["by_half_mag"]["all"]),
           "by 0.5-mag bin, clean set (FAIL / PASS / NE): " + "; ".join(
               f"{b['grvs'][0]:.1f}-{b['grvs'][1]:.1f} {b['FAIL']}/{b['PASS']}/{b['NE']}" for b in out["by_half_mag"]["clean"]),
           R.HDR]
    open(os.path.join(outdir, "counts.out"), "w").write("\n".join(txt) + "\n")
    print("\n".join(txt), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("epoch_dir")
    gp = ap.add_mutually_exclusive_group(required=True)
    gp.add_argument("--calibrate", action="store_true"); gp.add_argument("--counts", action="store_true")
    gp.add_argument("--score", action="store_true")
    ap.add_argument("--test", default=None, help="mock test: skip git guards and K0's exact match; write under work/")
    ap.add_argument("--nsky", type=int, default=NSKY)
    a = ap.parse_args()
    outdir = a.test or HERE
    stage = "calibrate" if a.calibrate else ("counts" if a.counts else "score")
    if a.test:
        assert os.path.abspath(outdir).startswith(WORK), "test outputs must stay under work/"
    os.makedirs(outdir, exist_ok=True)
    guard(stage, outdir, bool(a.test))
    S = R.load_sample_rv()
    ep = V1.read_epochs(a.epoch_dir, S["st"]["source_id"])
    if stage == "calibrate":
        stage_calibrate(S, ep, outdir, bool(a.test))
    elif stage == "counts":
        stage_counts(S, ep, outdir, a.nsky, bool(a.test))


if __name__ == "__main__":
    main()
