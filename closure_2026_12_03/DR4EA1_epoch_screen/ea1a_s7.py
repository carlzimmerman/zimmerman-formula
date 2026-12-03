"""DR4EA1 phase A, step S7: the 250 pc POST HOC run (draft section 3.2; information only; every row labelled POST HOC).

Runs ONLY after the S5 and S6 outputs are committed (checked here against git: s5_*.json, S5_SUMMARY.md, s6_h4ea.json
committed and unchanged in the working tree); it is the first code of this lane that opens the 250 pc catalogue's velocity
column. Rows: R (the registered 7,416), E (both stars pass the screen at FAR 3 %), E-complement, E x DR4BT1 / DR4HC1 RUWE
terciles (pair RUWE_max terciles over R), E x DR4HC1 over-luminosity flag (HC1's H1 ridge rule, replicated on the
catalogue stars). For each row, both footings, both statistics:
  gamma-hat  the frozen pipeline CLI (`python3 -B prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog <csv>`)
  r_b        DP8's CLI (`dp8_sepbins.py --catalog <csv> --out-json <json>`), inverse-variance weighted mean of the seven bins
References: DR4CS1's conditioned mocks (cs1_mocks.run, imported read-only, R = 64, seeds 20261203000 + k, conditioned on the
builder's cuts, distance window 0-250 pc): Newton + noise (+ perspective), T' (1.1375 / 1.1575, the 250 pc size), H1a (1.10),
H2 (the bare law, ARA5 M1 Arm A). H4-EA from s6_h4ea.json (x 1.0 central, x 0.5 / x 1.5 printed): the companion term of the
matching model subset. sigma_sys: the registered 250 pc (b) values for gamma-hat (sigma_sys_dr4.json), none registered for
r_b (0, printed). Words: DR4CS1's table (cs1_score.word_c / score_c, imported read-only) with the prefix "POST HOC:"; they
carry no verdict weight and do not change the registered label (UNDECIDED on both footings).
kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, math, os, subprocess, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = Path(os.environ.get("EA1_DATA", str(REPO / "real_research" / "data" / "widebinaries" / "dr4ea1")))   # override: code tests only
REL = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02"
CAT = REL / "wide_binaries_dr4.csv"
EXT = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract"
CS1 = REPO / "closure_2026_12_03" / "DR4CS1_shell_250_500pc"
LANE = "closure_2026_12_03/DR4EA1_epoch_screen"
FAR = 0.03
FOOTS = ("canonical", "alt")
TOP = ("The screen cannot separate Newton from a 10 % boost at 3 sigma (draft section 5; frozen criteria): companions at "
       "30-1,000 AU, which carry most of the modelled velocity bias, are invisible to 66 months of astrometry at these distances.")
PH = "POST HOC (sample seen 2026-12-02)"
REGLINE = "registered label unchanged: UNDECIDED on both footings"
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def committed_ok(paths):
    for p in paths:
        r = subprocess.run(["git", "log", "-1", "--format=%H", "--", p], cwd=REPO, capture_output=True, text=True)
        if not r.stdout.strip():
            return False, f"{p} not committed"
        d = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", p], cwd=REPO)
        if d.returncode != 0:
            return False, f"{p} differs from its committed version"
    return True, "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=64)
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--test-catalog", default="", help="CODE TEST ONLY: a synthetic catalogue (the real non-velocity columns "
                    "with v_perp_kms drawn from a Newtonian model); reads the dry-run S5 / S6 outputs, writes into data/dry_run/")
    a = ap.parse_args()
    global CAT, HERE
    if a.test_catalog:
        CAT = Path(a.test_catalog); HERE = DATA / "dry_run"
        P("CODE TEST on a synthetic catalogue (not data; nothing here is a result)")
    else:
        must = [f"{LANE}/{n}" for n in ("s5_calibration.json", "s5_controls.json", "s5_kchecks.json", "s5_injection.json",
                                        "s5_hashes.json", "S5_SUMMARY.md", "s6_h4ea.json", "s6_h4ea.out")]
        ok, why = committed_ok(must)
        if not ok:
            print(f"S7 REFUSED: {why} (S5 and S6 outputs must be committed before the velocity column is opened)")
            return 4
    sys.path.insert(0, str(CS1))
    import cs1_harness as H            # noqa: E402  read-only; hash-checks the frozen pipeline and DP8 at import
    import cs1_mocks as CM             # noqa: E402
    import cs1_score as CSC            # noqa: E402
    sys.path.pop(0)
    t0 = time.time()
    P(f"# DR4EA1 phase A, S7: the 250 pc run, {PH}")
    P(""); P(TOP); P(""); P(f"Every number below is {PH}; information only; {REGLINE}. kappa = 1/2 FITTED; footings never pooled; nothing adopted.")
    # ---- screen results (committed at S5)
    T = np.load(DATA / "stars.npz"); F = np.load(DATA / "flags.npz")
    assert np.array_equal(T["source_id"], F["source_id"])
    sid = T["source_id"]; passed = T["ok"] & ~F[f"flag_{FAR}"]
    ctrl = json.load(open(HERE / "s5_controls.json"))
    s6 = json.load(open(HERE / "s6_h4ea.json"))
    # ---- the catalogue, now opened in full (this is the first read of its velocity column by this lane)
    rows = list(csv.DictReader(open(CAT)))
    n = len(rows)
    s1 = np.array([int(r["source_id1"]) for r in rows]); s2 = np.array([int(r["source_id2"]) for r in rows])

    def st(x):
        i = np.clip(np.searchsorted(sid, x), 0, len(sid) - 1)
        have = sid[i] == x
        return have, have & T["ok"][i], have & passed[i]
    h1, e1, p1 = st(s1); h2, e2, p2 = st(s2)
    inE = p1 & p2
    counts = dict(pairs=n, both_delivered=int((h1 & h2).sum()), a_star_without_epoch_rows=int((~h1 | ~h2).sum()),
                  a_star_not_evaluable=int(((h1 & ~e1) | (h2 & ~e2)).sum()), E=int(inE.sum()), lost_to_screen=int((e1 & e2 & ~inE).sum()))
    P(f"\nCounts: {json.dumps(counts)}")
    # ---- per-star non-velocity columns for the subset rules
    S = np.load(EXT / "stage_A.npz")
    ss = S["source_id"]; o = np.argsort(ss)
    def col(k, x):
        i = o[np.clip(np.searchsorted(ss[o], x), 0, len(ss) - 1)]
        return np.asarray(S[k], float)[i]
    ru = np.fmax(col("ruwe", s1), col("ruwe", s2))
    q1, q2 = np.nanquantile(ru, [1 / 3, 2 / 3])
    # DR4HC1 H1 over-luminosity rule (hc1_run.py): ridge of M_G in 0.1 mag BP-RP bins of the catalogue stars (>= 20 stars)
    MG = {t: col("phot_g_mean_mag", x) + 5 * np.log10(col("parallax", x) / 100.0) for t, x in (("1", s1), ("2", s2))}
    cc = {t: col("bp_rp", x) for t, x in (("1", s1), ("2", s2))}
    allc = np.concatenate([cc["1"], cc["2"]]); allm = np.concatenate([MG["1"], MG["2"]]); okc = np.isfinite(allc) & np.isfinite(allm)
    edges = np.round(np.arange(-0.5, 5.0001, 0.1), 3); cen, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = okc & (allc >= lo) & (allc < hi)
        if mm.sum() >= 20:
            cen.append(0.5 * (lo + hi)); med.append(float(np.median(allm[mm])))
    cen, med = np.array(cen), np.array(med)
    flag, elig = {}, np.ones(n, bool)
    for t in "12":
        inr = np.isfinite(cc[t]) & (cc[t] >= cen[0]) & (cc[t] <= cen[-1]) & np.isfinite(MG[t])
        elig &= inr
        flag[t] = inr & (MG[t] < np.interp(np.where(inr, cc[t], cen[0]), cen, med) - 0.35)
    overlum = elig & (flag["1"] | flag["2"])
    subsets = {"R": np.ones(n, bool), "E": inE, "E_complement": ~inE,
               "E_ruwe_t1": inE & (ru <= q1), "E_ruwe_t2": inE & (ru > q1) & (ru <= q2), "E_ruwe_t3": inE & (ru > q2),
               "E_overluminous": inE & overlum, "E_not_overluminous": inE & elig & ~overlum}
    h4map = {"R": "R", "E": "E", "E_complement": "E_complement", "E_ruwe_t1": "E_ruwe_t1", "E_ruwe_t2": "E_ruwe_t2",
             "E_ruwe_t3": "E_ruwe_t3", "E_overluminous": "E", "E_not_overluminous": "E"}
    P(f"RUWE_max terciles over R: {q1:.4f} {q2:.4f}; over-luminous pairs (HC1 H1 rule) {int(overlum.sum())} of {int(elig.sum())} eligible")
    P("Subset sizes: " + ", ".join(f"{k} {int(v.sum())}" for k, v in subsets.items()))
    # ---- measured: frozen pipeline CLI and DP8 CLI on each subset CSV
    tmp = DATA / "s7_tmp"; tmp.mkdir(exist_ok=True)
    meas = {}
    procs = []
    for k, m in subsets.items():
        path = tmp / f"s7_{k}.csv"
        CSC.write_sample([r for r, mm in zip(rows, m) if mm], str(path))
        procs.append((k, CSC.run_pipeline_cli(str(path), str(tmp / f"s7_{k}_pipeline.log"))))
        if len(procs) >= a.nproc:
            kk, pp = procs.pop(0); pp.wait()
    for kk, pp in procs:
        pp.wait()
    for k in subsets:
        g = CSC.parse_cli(str(tmp / f"s7_{k}_pipeline.log"))
        rb = CSC.run_dp8_cli(str(tmp / f"s7_{k}.csv"), str(tmp / f"s7_{k}_dp8.json"))
        meas[k] = dict(gamma=g, rb=rb)
        if set(g) != set(FOOTS):
            raise SystemExit(f"S7 STOP: the pipeline CLI gave no fit line for {k} ({sorted(g)})")
    # ---- references: DR4CS1 conditioned mocks on the catalogue's non-velocity columns, window 0-250 pc
    c = CM.read_cols(str(CAT), CM.NONVEL_COLS)
    star = CM.load_star_errors(str(EXT / "stage_A.npz"), str(EXT / "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
    assert np.array_equal(c["source_id1"], s1) and np.array_equal(c["source_id2"], s2)
    hyps = ["H0_f1.0", "H0_f1.3", "H0_f1.5", "T_canonical", "T_alt", "H1a_canonical", "H1a_alt", "H2_canonical", "H2_alt"]
    P(f"\nreferences: cs1_mocks.run R = {a.R}, conditioned, window 0-250 pc ...")
    agg, _ = CM.run(c, star, subsets, hyps, R=a.R, nproc=a.nproc, rungs=False, log=P, select=True, dwin=(0.0, 250.0))
    zw = CM.plx_z_width(star)
    # ---- sigma_sys
    ssys = json.load(open(REL / "sigma_sys_dr4.json"))
    sb = {f: float(ssys[f]["b"]) for f in FOOTS}
    # ---- words
    res = dict(label=PH, top=TOP, registered=REGLINE, counts=counts, ruwe_terciles=[float(q1), float(q2)],
               n_overluminous=int(overlum.sum()), controls_all_pass=bool(ctrl["all_P1_P4_pass"]), sigma_sys_gamma_b=sb,
               sigma_sys_rb="not registered at 250 pc: 0", rows={})
    P(f"\nsigma_sys (registered 250 pc recipe (b)): canonical {sb['canonical']:.4f}, alt {sb['alt']:.4f}; r_b: none registered (0)")
    P(f"screen controls P1-P4 all pass: {ctrl['all_P1_P4_pass']}")
    hdr = (f"{'row':20s} {'foot':9s} {'stat':5s} {'N':>5s} {'x':>8s} {'s_fit':>7s} {'H0':>8s} {'H4-EA':>7s} {'x-H0':>8s} {'x-H0-H4':>8s} "
           f"{'H1a':>7s} {'H1b':>7s} {'H2':>7s} {'s_tot':>7s}  word")
    P("\n" + hdr)
    for k, m in subsets.items():
        res["rows"][k] = {}
        blk = s6["runs"]["1.0"][h4map[k]]
        for f in FOOTS:
            pred = CM.derived(agg[k], f, zw)
            for stat in ("gamma", "rb"):
                if stat == "gamma":
                    x, sfit = meas[k]["gamma"][f]["gamma"], meas[k]["gamma"][f]["sigma_fit"]; h4 = blk.get("gamma_proxy"); sys_ = sb[f]
                else:
                    x, sfit = meas[k]["rb"]["wmean"], meas[k]["rb"]["werr"]; h4 = blk.get("rb_comp"); sys_ = 0.0
                sc = CSC.score_c(x, sfit, pred, h4, h4 is not None, sys_, sys_, stat=stat, rmock=a.R)
                w = sc["word"]
                rb_ = sc["recipes"]["b"]
                if k.startswith("E") and k != "E_complement":
                    if not ctrl["all_P1_P4_pass"]:
                        w = "UNDECIDED (screen control failed)"
                    elif int(m.sum()) < 1000 and k == "E":
                        w = "NOT EVALUABLE"
                    elif sc["H1a"] is not None and (sc["H1a"] - sc["H0_plus_H4"]) < 3 * rb_["sigma_tot"]:
                        w = "UNDECIDED (no power)"
                sc["word_final"] = f"POST HOC: {w}"
                sc["n_pairs"] = int(m.sum())
                sc["H4_EA_band"] = {s_: s6["runs"][s_][h4map[k]].get("gamma_proxy" if stat == "gamma" else "rb_comp") for s_ in ("0.5", "1.0", "1.5")}
                res["rows"][k][f"{f}|{stat}"] = sc
                P(f"{k:20s} {f:9s} {stat:5s} {int(m.sum()):5d} {x:8.4f} {sfit:7.4f} {sc['H0']:8.4f} {sc['H4']:7.4f} {x - sc['H0']:+8.4f} "
                  f"{x - sc['H0_plus_H4']:+8.4f} {sc['H1a']:7.4f} {sc['H1b']:7.4f} {sc['H2']:7.4f} {rb_['sigma_tot']:7.4f}  {sc['word_final']}")
    res["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "s7_result.json").write_text(json.dumps(res, indent=1, default=float))
    (HERE / "s7_posthoc.out").write_text("\n".join(OUT) + "\n")
    # RESULT.md: first lines say what the screen cannot do
    s5 = (HERE / "S5_SUMMARY.md").read_text().split("\n")
    lines = ["# DR4EA1 phase A RESULT (250 pc, POST HOC)", "", f"**{TOP}**", "",
             f"Every 250 pc number here is {PH}: information only; {REGLINE}. kappa = 1/2 FITTED; footings never pooled; "
             "nothing adopted. Words below come from DR4CS1's table with the prefix \"POST HOC:\" and carry no verdict weight.", "",
             "## Screen (S5, committed before any pair velocity was opened)", ""] + [ln for ln in s5[4:] if ln.strip()] + [
             "", "## H4-EA (S6, committed before any pair velocity was opened)", "",
             f"E, multiplicity x 1.0: r_b {s6['H4_EA']['central_x1.0']['rb']:+.4f}, gamma proxy {s6['H4_EA']['central_x1.0']['gamma']:+.4f}; "
             f"x 0.5: {s6['H4_EA']['x0.5']['rb']:+.4f} / {s6['H4_EA']['x0.5']['gamma']:+.4f}; x 1.5: {s6['H4_EA']['x1.5']['rb']:+.4f} / "
             f"{s6['H4_EA']['x1.5']['gamma']:+.4f}.", "", "## The 250 pc rows (S7, POST HOC)", "", "```"] + [x.lstrip("\n") for x in OUT[next(i for i, x in enumerate(OUT) if x.endswith(hdr)):]] + ["```", "",
             f"Counts: {json.dumps(counts)}", "", "Files: s7_result.json, s7_posthoc.out, s5_*.json, s6_h4ea.json. Phase B (the shell) is held for "
             "the owner's own word."]
    (HERE / "RESULT.md").write_text("\n".join(lines) + "\n")
    P(f"\nS7 done in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
