#!/usr/bin/env python3
"""DR4RVV1 scorer (criteria FROZEN_CRITERIA.md ac219a7d95, departures D1-D5). Three stages, in order, each on the normalised
epoch directory EPOCH_DIR (section 1 as transcribed by D5: epoch_rv.csv with source_id,t_yr,rv,rv_err,valid,invalid_scatter,
one row per rvs_epoch_parameters_single transit, rows with rv_invalid_reason bit 15 (duplicate) or bit 11 (no RV) dropped,
valid = rv_validity_flag, invalid_scatter = (not valid) and bit 9; double_lined.txt = DOUBLE product OR rv_assumed_sb2 OR
bit 62, with double_lined_sources.csv beside it; source_validity.csv not written (D5); optional
astrometric_motion_corrected.txt):
  python3 -I -B rvv1_score.py EPOCH_DIR --calibrate     reads epoch RVs only -> calibration.json (commit it before going on)
  python3 -I -B rvv1_score.py EPOCH_DIR --counts        epoch RVs + non-velocity columns -> counts.json / counts.out, and the
                                                        mock predictions on the realised QUIET pairs (power BEFORE velocities)
  python3 -I -B rvv1_score.py EPOCH_DIR --score         the only run that reads pair velocities -> score.json / score.out
Guards: the criteria commit must exist; --counts and --score refuse unless calibration.json is committed and unchanged;
--score refuses unless counts.json is committed, and refuses a second run (score_done.json is written first).
--test OUTDIR skips the git guards and writes only under OUTDIR (mock epoch files and a mock catalogue; used before any real
value exists). Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this
lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, csv, io, json, math, subprocess, time
import numpy as np
import rvv1_lib as R

L = R.L
NSKY = 32
HYP_SEED = 20261205950


def git_ok(args):
    return subprocess.run(["git"] + args, cwd=R.ROOT, capture_output=True).returncode == 0


def guard(stage, outdir, test):
    if test:
        return
    assert git_ok(["cat-file", "-e", R.CRITERIA_COMMIT + "^{commit}"]), "criteria commit missing: refusing"
    if stage in ("counts", "score"):
        cal = os.path.relpath(os.path.join(outdir, "calibration.json"), R.ROOT)
        assert git_ok(["ls-files", "--error-unmatch", cal]) and git_ok(["diff", "--quiet", "HEAD", "--", cal]), \
            "calibration.json not committed (or changed since): refusing"
    if stage == "score":
        cnt = os.path.relpath(os.path.join(outdir, "counts.json"), R.ROOT)
        assert git_ok(["ls-files", "--error-unmatch", cnt]) and git_ok(["diff", "--quiet", "HEAD", "--", cnt]), \
            "counts.json not committed: refusing"
        done = os.path.join(outdir, "score_done.json")
        assert not os.path.exists(done), "--score has already run once: refusing"
        json.dump({"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, open(done, "w"))


# ---------------------------------------------------------------- epoch files
def read_epochs(d, ids):
    want = set(int(x) for x in ids)
    per = {}
    with open(os.path.join(d, "epoch_rv.csv")) as fh:
        for r in csv.DictReader(fh):
            s = int(r["source_id"])
            if s not in want:
                continue
            per.setdefault(s, []).append((float(r["t_yr"]), float(r["rv"]), float(r["rv_err"]), int(r.get("valid", 1) or 1),
                                          int(r.get("invalid_scatter", 0) or 0)))
    srcv = {}
    p = os.path.join(d, "source_validity.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            srcv[int(r["source_id"])] = (int(r["valid"]), int(r.get("scatter_like", 0) or 0))
    dl = set()
    p = os.path.join(d, "double_lined.txt")
    if os.path.exists(p):
        dl = set(int(x) for x in open(p).read().split())
    amc = set()
    p = os.path.join(d, "astrometric_motion_corrected.txt")
    if os.path.exists(p):
        amc = set(int(x) for x in open(p).read().split())
    return per, srcv, dl, amc


def star_status(ids, per, srcv, dl, f):
    """section 2 with D2 (dropped-one lines; source-level validity rule)."""
    n2 = len(ids)
    status = np.full(n2, "NE", dtype=object)
    chi2 = np.full(n2, np.nan); dof = np.full(n2, np.nan)
    info = []
    for j, s in enumerate(ids):
        s = int(s)
        if s in srcv and srcv[s][0] == 0:
            status[j] = "FAIL" if srcv[s][1] else "NE"
            info.append("source-invalid"); continue
        rows = per.get(s, [])
        if not rows:
            info.append("no-epochs"); continue
        a = np.array(rows, float)
        valid = a[:, 3] == 1
        r = R.star_test(a[valid, 0], a[valid, 1], a[valid, 2], f=f[j], double=(s in dl),
                        n_invalid_scatter=int(((~valid) & (a[:, 4] == 1)).sum()), n_all=len(a))
        status[j] = r["status"]
        if r["status"] != "NE" and np.isfinite(r["chi2"]):
            chi2[j] = r["chi2_raw"]; dof[j] = max(r["n"] - 1, 1)
        info.append(r.get("why", ""))
    return status, chi2, dof


# ---------------------------------------------------------------- stages
def stage_calibrate(S, ep, outdir):
    st = S["st"]
    status, chi2, dof = star_status(st["source_id"], *ep[:3], np.ones(2 * S["n"]))
    ok = np.isfinite(chi2)
    cal = R.calibrate(chi2[ok], dof[ok], st["grvs"][ok])
    out = dict(note="C1 label-blind calibration (no pair velocity read). " + R.HDR, bins=cal, n_stars=int(ok.sum()),
               relayed_prior_open_clusters=1.6)
    L.jdump(out, os.path.join(outdir, "calibration.json"))
    print("calibration: " + "; ".join(f"G_RVS {a:.0f}-{b:.0f}: f {c:.3f} (n {d})" for a, b, c, d in cal), flush=True)


def labels_from(S, ep, cal):
    st, n = S["st"], S["n"]
    f = R.f_of(cal, st["grvs"])
    status, _, _ = star_status(st["source_id"], *ep[:3], f)
    return status, R.pair_labels(status[:n], status[n:])


def mock_predictions(S, ep, cal, quiet_list, nsky, seed0):
    """32 skies each of P-0, H_N (P-DR4 companions, mock veto with each star's real transit times and errors where present,
    central case otherwise) and H_B (registered-size boost, per footing): gamma-hat and group medians on the realised QUIET
    pairs that the mock also calls QUIET (H_N) or on all realised QUIET pairs (P-0, H_B)."""
    import rvv1_forecast as FC
    sf = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))["sf_dr4"]
    pool = L.load_pool(); mods = L.models()
    per = ep[0]
    st, n = S["st"], S["n"]
    out = {}
    for h in ("P0", "PDR4", "TRc", "TRa"):
        sk = []
        for k in range(nsky):
            pop, tmpl = FC.hyp_def(h, sf)
            seed = seed0 + 1000 * FC.HYPS[h] + k
            txt, ki, _, _ = L.run_sky(S, pool, pop, seed, tmpl)
            sky = FC.LAST[0]
            rdr = list(csv.reader(io.StringIO(txt))); header, rows = rdr[0], rdr[1:]
            sel = np.isin(ki, quiet_list)
            if pop is not None:
                cs = L.cat_star(*sky.cs)
                rng = np.random.default_rng([seed, 41])
                stat = np.full(2 * n, "PASS", dtype=object)
                for j in np.flatnonzero(cs["has"]):
                    s = int(st["source_id"][j])
                    if s not in per:
                        continue
                    a = np.array(per[s], float); a = a[a[:, 3] == 1]
                    if len(a) == 0:
                        continue
                    v = a[:, 2] * R.f_of(cal, st["grvs"][j:j + 1])[0] * rng.standard_normal(len(a)) + R.rv_curve(
                        {kk[3:]: cs[kk] for kk in cs if kk.startswith("el_")}, j, a[:, 0] - a[:, 0].min())
                    stat[j] = R.star_test(a[:, 0], v, a[:, 2], f=R.f_of(cal, st["grvs"][j:j + 1])[0])["status"]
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


def stage_counts(S, ep, outdir, nsky):
    st, n = S["st"], S["n"]
    cal = json.load(open(os.path.join(outdir, "calibration.json")))["bins"]
    status, lab = labels_from(S, ep, cal)
    c = S["c"]
    gf = np.maximum(st["grvs"][:n], st["grvs"][n:])
    Mt = c["M1_msun"] + c["M2_msun"]
    rmax = np.maximum(st["ruwe"][:n], st["ruwe"][n:])
    th = S["th"]
    out = dict(note="counts and make-up BEFORE any pair velocity of the subsample. " + R.HDR, counts={}, makeup={})
    for x in ("QUIET", "ACTIVE", "NE"):
        m = lab == x
        out["counts"][x] = int(m.sum())
        out["makeup"][x] = dict(fainter_grvs_median=float(np.median(gf[m])) if m.any() else None,
                                Mt_median=float(np.median(Mt[m])) if m.any() else None,
                                share_light_half=float(np.mean(Mt[m] < S["edges"]["Mt_median"])) if m.any() else None,
                                share_top_ruwe_third=float(np.mean(rmax[m] >= S["edges"]["ruwe_terciles"][1])) if m.any() else None,
                                theta_terciles=[int((m & (np.digitize(th, np.quantile(th, [1 / 3, 2 / 3])) == t3)).sum()) for t3 in range(3)])
    # C2: clean stars (lowest RUWE third, not in nss_multiplicity)
    from astropy.io import fits
    mult = np.asarray(fits.open(os.path.join(L.EXT, "nss_ids", "nss_multiplicity_ids.fits"))[1].data["source_id"], np.int64)
    inm = np.isin(st["source_id"], mult)
    ru = st["ruwe"]
    ev = status != "NE"
    clean = ev & ~inm & (ru < np.quantile(ru, 1 / 3))
    c2 = float(np.mean(status[clean] == "FAIL")) if clean.any() else float("nan")
    out["C2"] = dict(fail_rate_clean=c2, n=int(clean.sum()), status="PASS" if not (c2 > 0.25) else "FAIL")
    pm, po = ev & inm, ev & ~inm
    if pm.sum() < 30:
        out["C3"] = dict(status="NOT EVALUABLE", n_mult=int(pm.sum()))
    else:
        r1, r2 = np.mean(status[pm] == "FAIL"), np.mean(status[po] == "FAIL")
        se = math.sqrt(r1 * (1 - r1) / pm.sum() + r2 * (1 - r2) / po.sum())
        out["C3"] = dict(rate_mult=float(r1), rate_rest=float(r2), z=float((r1 - r2) / se) if se > 0 else float("nan"),
                         status="PASS" if (se > 0 and (r1 - r2) / se > 2) else "FAIL", n_mult=int(pm.sum()))
    amc = ep[3]
    out["astrometric_motion_corrected_share"] = {x: float(np.mean([int(s) in amc for s in np.r_[c["sid1"][lab == x], c["sid2"][lab == x]]]))
                                                 if (lab == x).any() else None for x in ("QUIET", "ACTIVE")}
    quiet = np.flatnonzero(lab == "QUIET")
    pred = mock_predictions(S, ep, cal, quiet, nsky, HYP_SEED) if len(quiet) >= 200 else {}
    out["pred"] = pred
    out["labels"] = lab.tolist()
    out["star_status"] = status.tolist()
    pw = {}
    for f, hb in (("canonical", "TRc"), ("alt", "TRa")):
        if not pred:
            pw[f] = dict(S=float("nan"), word_if_low="NO POWER"); continue
        gN = np.array([x["fit"][f]["g"] for x in pred["PDR4"] if "canonical" in x["fit"]])
        gB = np.array([x["fit"][f]["g"] for x in pred[hb] if "canonical" in x["fit"]])
        Sx = (gB.mean() - gN.mean()) / gN.std(ddof=1) if len(gN) > 2 and len(gB) > 2 else float("nan")
        pw[f] = dict(mu_N=float(gN.mean()), sd_N=float(gN.std(ddof=1)), mu_B=float(gB.mean()), sd_B=float(gB.std(ddof=1)), S=float(Sx))
    out["power"] = pw
    L.jdump(out, os.path.join(outdir, "counts.json"))
    txt = [f"counts: {out['counts']}", f"make-up: {out['makeup']}", f"C2: {out['C2']}", f"C3: {out['C3']}",
           f"power: {pw}", R.HDR]
    open(os.path.join(outdir, "counts.out"), "w").write("\n".join(txt) + "\n")
    print("\n".join(txt), flush=True)


def stage_score(S, ep, outdir, catalog):
    n = S["n"]
    C = json.load(open(os.path.join(outdir, "counts.json")))
    lab = np.array(C["labels"], dtype=object)
    mods = L.models()
    rows = list(csv.reader(open(catalog))); header, rows = rows[0], rows[1:]
    i1, i2 = header.index("source_id1"), header.index("source_id2")
    key = {(int(r[i1]), int(r[i2])): r for r in rows}
    key.update({(int(r[i2]), int(r[i1])): r for r in rows})
    c = S["c"]
    rows = [key.get((int(a), int(b))) for a, b in zip(c["sid1"], c["sid2"])]
    have = np.array([r is not None for r in rows])
    lab = np.where(have, lab, "MISSING")
    rows = [r if r is not None else rows[0] if rows[0] is not None else None for r in rows]
    tmp = os.path.join(R.WORK, f"cat_aligned_{os.getpid()}.csv")
    os.makedirs(R.WORK, exist_ok=True)
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header)
        for r in rows:
            w.writerow(r)
    import rvv1_forecast as FC
    fits = {x: FC.fit_rows(header, rows, lab == x, mods, np.random.default_rng([HYP_SEED, 7, i])) for i, x in enumerate(("QUIET", "ACTIVE", "NE"))}
    gN, vt, _ = L.W.ingest_csv(tmp)
    os.remove(tmp)
    vt = np.where(have, vt, np.nan)
    c, st = S["c"], S["st"]
    rmax = np.maximum(st["ruwe"][:n], st["ruwe"][n:])
    Mt = c["M1_msun"] + c["M2_msun"]
    q = lab == "QUIET"
    gq = L.group_medians(c["sep_kAU"][q], Mt[q], rmax[q], vt[q], S["edges"])
    P0 = [x["grp"] for x in C["pred"]["P0"] if x["grp"]]
    res = dict(note="the only scoring run. " + R.HDR, fits=fits, words={})
    out = [f"fits: {fits}"]
    # excess on QUIET against P-0 skies of the same pairs; secondary statistics
    ex = {}
    for g in ("S", "M", "R"):
        ref = np.nanmean(np.array([p[g] for p in P0], float), 0)
        ex[g] = (np.array(gq[g]) / ref - 1).tolist()
        for h in ("PDR4", "TRc"):
            E = np.array([np.array(x["grp"][g]) / ref - 1 for x in C["pred"][h] if x["grp"]], float)
            res.setdefault("pred_excess", {}).setdefault(h, {})[g] = dict(mean=np.nanmean(E, 0).tolist(), sd=np.nanstd(E, 0, ddof=1).tolist())
    res["excess_quiet"] = ex
    sec = dict(mass_light_minus_heavy=ex["M"][0] - ex["M"][1], ruwe_top_minus_lower=ex["R"][2] - 0.5 * (ex["R"][0] + ex["R"][1]))
    res["secondary"] = sec
    # D1: QUIET minus ACTIVE as median-vtilde differences when ACTIVE < 1,000 pairs; T3 permutation reference (50 shuffles)
    m = vt < L.W.VTCAP
    def med(sel):
        return float(np.median(vt[sel & m])) if (sel & m).sum() >= 20 else float("nan")
    dQA = med(lab == "QUIET") - med(lab == "ACTIVE")
    res["quiet_minus_active_median_vt"] = dQA
    # T3 on the data: 50 shuffles of the star statuses within 0.5-mag G_RVS bins among evaluable stars
    stt = np.array(C["star_status"], dtype=object)
    ev = stt != "NE"
    b = np.floor(st["grvs"] * 2).astype(int)
    sh = []
    for k in range(50):
        srng = np.random.default_rng([HYP_SEED, 61, k])
        s2 = stt.copy()
        for bb in np.unique(b[ev]):
            idx = np.flatnonzero(ev & (b == bb)); s2[idx] = s2[srng.permutation(idx)]
        l2 = np.where(have, R.pair_labels(s2[:n], s2[n:]), "MISSING")
        sh.append(med(l2 == "QUIET") - med(l2 == "ACTIVE"))
    sh = np.array(sh)
    res["T3_data"] = dict(shuffled_mean=float(np.nanmean(sh)), shuffled_sd=float(np.nanstd(sh, ddof=1)),
                          perm_share_at_or_beyond=float(np.mean(np.abs(sh) >= abs(dQA))) if np.isfinite(dQA) else float("nan"))
    # C4 and words
    for f in ("canonical", "alt"):
        pw = C["power"][f]
        fq = fits["QUIET"]
        if not fq or f not in fq:
            res["words"][f] = "NO POWER (QUIET under 200 pairs)"; continue
        g, kap = fq[f]["g"], fq[f]["kap"]
        # C4 per D4: kappa and the anchor-bin median must match at least one frozen prediction for the same pairs
        hb = "TRc" if f == "canonical" else "TRa"
        match, c4d = [], {}
        for h in ("P0", "PDR4", hb):
            ks = [x["fit"][f]["kap"] for x in C["pred"][h] if f in x["fit"]]
            an = [x["fit"]["med_vt_anchor_can"] for x in C["pred"][h] if "med_vt_anchor_can" in x["fit"]]
            if len(ks) < 3 or len(an) < 3:
                continue
            zk = (kap - np.mean(ks)) / np.std(ks, ddof=1); za = (fq["med_vt_anchor_can"] - np.mean(an)) / np.std(an, ddof=1)
            c4d[h] = dict(z_kappa=float(zk), z_anchor=float(za))
            if abs(zk) <= 2 and abs(za) <= 2:
                match.append(h)
        c4 = len(match) > 0
        da = c4d
        res.setdefault("C4_registered_kappa_window_flag", {})[f] = bool(0.95 <= kap <= 1.05)
        fails = [k for k, ok in (("C2", C["C2"]["status"] == "PASS"), ("C3", C["C3"]["status"] != "FAIL"), ("C4", c4)) if not ok]
        if fails:
            w = "NO WORD (" + ", ".join(fails) + " fail)"
        elif not (pw["S"] >= 2):
            w = f"NO POWER (S = {pw['S']:.2f})"
        else:
            zN = (g - pw["mu_N"]) / pw["sd_N"]; zB = (pw["mu_B"] - g) / pw["sd_B"]
            if zN >= 2 and zB < 2:
                w = "EXCESS PERSISTS ON RV-QUIET PAIRS"
            elif zB >= 2 and abs(zN) < 2:
                w = "EXCESS FALLS TO THE COMPANION PREDICTION"
            else:
                w = "BETWEEN"
            w += f" (g {g:.4f}; (g - mu_N)/sd_N {zN:+.2f}; (mu_B - g)/sd_B {zB:+.2f})"
        res["words"][f] = w
        res.setdefault("C4", {})[f] = dict(kappa=kap, anchor=fq["med_vt_anchor_can"], z=c4d, matches=match, status="PASS" if c4 else "FAIL")
        out.append(f"[{f}] kappa {kap:.4f} (registered window [0.95, 1.05]: {0.95 <= kap <= 1.05}); C4 matches {match or 'none'} {c4d}; WORD: {w}")
    out.append(f"QUIET minus ACTIVE median vtilde {dQA:+.4f}; secondary {sec}")
    out.append(R.HDR)
    L.jdump(res, os.path.join(outdir, "score.json"))
    open(os.path.join(outdir, "score.out"), "w").write("\n".join(out) + "\n")
    print("\n".join(out), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("epoch_dir")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--calibrate", action="store_true"); g.add_argument("--counts", action="store_true"); g.add_argument("--score", action="store_true")
    ap.add_argument("--test", default=None, help="mock test: skip git guards, write under this directory")
    ap.add_argument("--catalog", default=L.CSV_REG); ap.add_argument("--nsky", type=int, default=NSKY)
    a = ap.parse_args()
    outdir = a.test or R.HERE
    stage = "calibrate" if a.calibrate else ("counts" if a.counts else "score")
    if a.test:
        assert os.path.abspath(outdir).startswith(R.WORK), "test outputs must stay under work/"
        assert a.catalog != L.CSV_REG or stage != "score", "test mode scores a mock catalogue only"
    os.makedirs(outdir, exist_ok=True)
    guard(stage, outdir, bool(a.test))
    S = R.load_sample_rv()
    ep = read_epochs(a.epoch_dir, S["st"]["source_id"])
    if stage == "calibrate":
        stage_calibrate(S, ep, outdir)
    elif stage == "counts":
        stage_counts(S, ep, outdir, a.nsky)
    else:
        stage_score(S, ep, outdir, a.catalog)


if __name__ == "__main__":
    main()
