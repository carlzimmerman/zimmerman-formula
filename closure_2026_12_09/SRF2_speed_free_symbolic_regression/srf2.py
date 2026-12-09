"""
SRF2 driver.  Stages (each writes its own file; parts are checkpointed so a killed run restarts where it stopped):

  python3 -B srf2.py leak        -> srf2_leak.out / .json       (section 2, before any fit)
  python3 -B srf2.py controls    -> srf2_controls.out / .json   (K0, K1, K2)
  python3 -B srf2.py --mutate    -> srf2_MUTATE.out             (a0 x 10: K0 must fail -> NO VERDICT)
  python3 -B srf2.py search      -> work/parts/*.json           (full GP grid, both footings, graded in full)
  python3 -B srf2.py nulls       -> work/parts/*.json           (N1 label shuffle, N2 feature shuffle)
  python3 -B srf2.py report      -> srf2_main.out / .json, survivors.csv, front_graded.csv

Criteria: FROZEN_CRITERIA.md.  No network.  Footings never pooled.  kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, itertools, signal, time, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srf2_core as C   # noqa: E402

WORK = os.path.join(HERE, "work")
PARTS = os.path.join(WORK, "parts")
os.makedirs(PARTS, exist_ok=True)
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def save(name):
    open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")


HEAD = ("SRF2; information only; adopts nothing; changes no gate word (G10c stays FAILS / FAILS); kappa = 1/2 and "
        "5.41 FITTED; footings never pooled; no network")
CLEAN_FILE = os.path.join(HERE, "srf2_leak.json")


def clean_cols():
    return json.load(open(CLEAN_FILE))["clean_cols"]


# ------------------------------------------------------------------ section 2: leak test
def leak(D):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.metrics import roc_auc_score
    P(HEAD)
    P("\n== L1/L2 leak test on the 8 like-for-like features (105 HUD vs 175 SPARC galaxies)")
    X = D.Xall
    y = np.r_[np.ones(D.nH), np.zeros(X.shape[0] - D.nH)]
    res = dict(single={}, identities=[], shared=[])
    P("  feature  HUD 5/50/95            SPARC 5/50/95          AUC(HUD > SPARC)")
    for j, f in enumerate(C.FEATS_ALL):
        a = roc_auc_score(y, X[:, j])
        res["single"][f] = a
        qh = np.percentile(X[:D.nH, j], [5, 50, 95]); qs = np.percentile(X[D.nH:, j], [5, 50, 95])
        P("  %-6s %6.2f %6.2f %6.2f    %6.2f %6.2f %6.2f    %.3f" % (f, *qh, *qs, a))

    def l1(cols):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
        p = cross_val_predict(m, X[:, cols], y, cv=StratifiedKFold(5, shuffle=True, random_state=0),
                              method="predict_proba")[:, 1]
        return float(roc_auc_score(y, p))

    cols = list(range(len(C.FEATS_ALL)))
    res["L1_all"] = l1(cols)
    P(f"  L1 logistic 5-fold AUC on all 8: {res['L1_all']:.3f}")
    rnd = 0
    while True:
        rnd += 1
        found = []
        for k in (2, 3):
            for sub in itertools.combinations(cols, k):
                for si, (lo, hi) in enumerate(((0, D.nH), (D.nH, X.shape[0]))):
                    A = X[lo:hi][:, sub]
                    w, V = np.linalg.eigh(np.cov(A.T))
                    v = V[:, 0] / np.max(np.abs(V[:, 0]))
                    sd_in = float(np.std(A @ v))
                    other = X[D.nH:] if si == 0 else X[:D.nH]
                    sd_out = float(np.std(other[:, sub] @ v))
                    if sd_in < 0.01:
                        comb = " ".join("%+.3f %s" % (c, C.FEATS_ALL[s]) for c, s in zip(v, sub))
                        z = X[:, sub] @ v
                        a = float(roc_auc_score(y, z)); a = max(a, 1 - a)
                        rec = dict(sub=[C.FEATS_ALL[s] for s in sub], comb=comb, sample="HUD" if si == 0 else "SPARC",
                                   sd_in=sd_in, sd_out=sd_out, auc=a, round=rnd)
                        if sd_out >= 5 * max(sd_in, 1e-12) and sd_out >= 0.01:
                            found.append(rec)
                        elif rnd == 1 and si == 0:
                            res["shared"].append(rec)
        if rnd == 1:
            P("  shared identities (tight in BOTH samples: one recipe, so no sample label; listed, not removed):")
            for r in res["shared"]:
                P(f"    {r['comb']}: SD HUD {r['sd_in']:.1e}, SPARC {r['sd_out']:.1e}")
        if not found:
            break
        P(f"  round {rnd}: {len(found)} construction identities:")
        for r in found:
            P(f"    {r['comb']} tight in {r['sample']} (SD {r['sd_in']:.1e}) vs {r['sd_out']:.3f}; AUC {r['auc']:.3f}")
        res["identities"] += found
        cand = sorted({s for r in found for s in r["sub"]}, key=lambda f: -abs(res["single"][f] - 0.5))
        drop = C.FEATS_ALL.index(cand[0])
        P(f"  drop {C.FEATS_ALL[drop]}")
        cols = [c for c in cols if c != drop]
    res["clean_cols"] = cols
    res["clean_feats"] = [C.FEATS_ALL[c] for c in cols]
    res["L1_clean"] = l1(cols)
    res["leak_limited"] = len(cols) < 3
    P(f"  construction identities found: {len(res['identities'])}; cleaned set {res['clean_feats']}; "
      f"L1 AUC on it {res['L1_clean']:.3f}")
    P("  (a high AUC from physics is not a leak and stays: A1 itself asks the correction to separate the samples)")
    P(f"  LEAK-LIMITED by L2: {res['leak_limited']}")
    json.dump(res, open(CLEAN_FILE, "w"), indent=1)
    save("srf2_leak.out")


# ------------------------------------------------------------------ section 7: controls
def k0(D, label=""):
    ok = True
    for f, rec, ref in (("canonical", -0.647, 0.05627), ("alt", -0.686, 0.05583)):
        m = float(np.median(D.row[f]["Dh"]))
        r, u = D.pd1_grade(f, np.zeros(len(D.names_sp)), 1)
        good = abs(m - rec) <= 1e-3 and abs(r - ref) <= 3e-5
        ok &= good
        P(f"  K0{label} [{f}] F = 0: HUD median {m:+.4f} (record {rec}), PD1 rms {r:.5f} (record {ref}) -> "
          f"{'PASS' if good else 'FAIL'}")
    return bool(ok)


def k0_thirteen(D):
    """SR_LAW's 13 on their own SR features (EXT, as the audit built them), graded with this lane's E1 per-point grader"""
    import pandas as pd
    import re as _re
    VF = os.path.join(C.REPO, "closure_2026_12_09", "VFR1_speed_free_regrade")
    J = json.load(open(os.path.join(VF, "vfr1_main.json")))["thirteen"]
    SP0 = D.SP
    ext = {r["name"]: dict(r) for r in SP0}
    for r in C.K.load_sparc(require_lowq=False):
        if r["name"] in ext:
            continue
        Ms, Mg = .5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9; M = Ms + Mg
        v = float(np.interp(r["Reff"], r["R"], r["Vo"] / 1e3)); gmean = np.mean(r["gNv"])
        ext[r["name"]] = dict(lgb=np.log10(gmean / 1e-10), lsig=np.log10(M / (2 * np.pi * r["Reff"] ** 2) / 1e7),
                              lj=np.log10(v * r["Reff"]), fg=Mg / M, lmb=np.log10(M / 1e8),
                              lr=np.log10(np.mean(r["R"])), lreff=np.log10(r["Reff"]),
                              lv=np.log10(max(v, 1e-3) / 10))
    fits = {}
    dev = 0.0
    for k, rec in J.items():
        run, eq = k.split(" ", 1)
        fits.setdefault(run, json.load(open(os.path.join(C.SRL, f"fit_{run}.json"))))
        feats = fits[run]["feats"]
        fn = C.E.compile_eq(eq, len(feats))
        Fs = np.zeros(len(D.names_sp))
        for i, nm in enumerate(D.names_sp):
            if nm in ext:
                with np.errstate(all="ignore"):
                    v = float(np.clip(fn(*[ext[nm][f] for f in feats]), -6, 3))
                Fs[i] = v if np.isfinite(v) else 0.0
        r, u = D.pd1_grade("canonical", Fs, 1, clip=(-8.0, 2.0))
        d = abs(r - rec["S0"]["pd1"]["local multiplier"]["rms"])
        dev = max(dev, d)
    ok = dev <= 1e-9 and len(J) == 13
    P(f"  K0 SR_LAW's 13 (speed-carrying, S0) through this lane's E1 per-point grader vs VFR1 local multiplier: "
      f"max |d rms| {dev:.1e} over {len(J)} -> {'PASS' if ok else 'FAIL'}")
    return bool(ok), dev


def plant(D, foot, cols, seed=7):
    j = C.FEATS_ALL.index("lsig")
    c = 0.5 * (np.median(D.Xall[:D.nH, j]) + np.median(D.Xall[D.nH:, j]))
    Pg = -0.6 / (1 + np.exp((D.Xall[:, j] - c) / 0.25))
    rng = np.random.default_rng(seed)
    e = rng.normal(0, 0.05, D.nH + len(D.sr_idx))
    Dh = Pg[:D.nH] + e[:D.nH]
    Ds = Pg[D.sr_idx] + e[D.nH:]
    return Pg, (Dh, Ds), e, c


def controls(D):
    P(HEAD)
    P("\n== controls")
    res = {}
    res["K0"] = k0(D)
    ok13, dev = k0_thirteen(D)
    res["K0_13"] = dict(ok=ok13, maxdev=dev)
    cols = clean_cols()
    if "lsig" not in [C.FEATS_ALL[c] for c in cols]:
        P("  K1: lsig not in the cleaned set; the plant uses lsig anyway through the full table")
    for f in C.FOOTS:
        Pg, pl, e, c = plant(D, f, cols)
        out = {}
        for lab, perm in (("K1", None), ("K2", "N2")):
            pm = None
            if perm == "N2":
                rng = np.random.default_rng(99)
                pm = np.stack([rng.permutation(D.Xall.shape[0]) for _ in cols], axis=1)
            Pr = C.Problem(D, f, 1, cols, perm=pm, plant=pl)
            best, cache = C.run_gp(Pr, "O2", 15, seed=0, plant_fit=True)
            sb = min(best.values(), key=lambda v: v[0])
            t = sb[1]
            F = np.clip(C.F_gal(t, Pr.X), -3, 0)
            rows = np.r_[np.arange(D.nH), D.sr_idx]
            r = float(np.corrcoef(F[rows], Pg[rows])[0, 1]) if np.std(F[rows]) > 0 else 0.0
            Dh, Ds, _, _ = Pr.rows_after(F)
            rec = abs(float(np.median(Dh)) - float(np.median(e[:D.nH])))
            okk = (r >= 0.9 and rec <= 0.05) if lab == "K1" else (r < 0.5)
            out[lab] = dict(expr=C.show(t, Pr.feats), r=r, hud_med_after=float(np.median(Dh)), rec_dev=rec, ok=okk,
                            members=len(cache))
            P(f"  {lab} [{f}] plant P = -0.6/(1+exp((lsig-{c:.3f})/0.25)); best {C.show(t, Pr.feats)}; r(F,P) "
              f"{r:+.3f}; HUD median after {np.median(Dh):+.3f} (noise median {np.median(e[:D.nH]):+.3f}) -> "
              f"{'PASS' if okk else 'FAIL'}")
        res[f] = out
    allok = res["K0"] and ok13 and all(res[f][k]["ok"] for f in C.FOOTS for k in ("K1", "K2"))
    res["all_pass"] = bool(allok)
    P(f"\ncontrols: {'ALL PASS' if allok else 'FAILED -> NO VERDICT'}")
    json.dump(res, open(os.path.join(HERE, "srf2_controls.json"), "w"), indent=1, default=float)
    save("srf2_controls.out")


# ------------------------------------------------------------------ search and nulls (checkpointed parts)
GD = {}


def _init():
    os.nice(5)


def task(spec):
    tag = spec["tag"]
    fn = os.path.join(PARTS, tag + ".json")
    if os.path.exists(fn):
        return tag, "skip"
    D = GD["D"]
    cols = spec["cols"]
    pm = None
    if spec.get("null") == "N1":
        pm = np.random.default_rng(1000 + spec["rep"]).permutation(D.Xall.shape[0])
    elif spec.get("null") == "N2":
        rng = np.random.default_rng(2000 + spec["rep"])
        pm = np.stack([rng.permutation(D.Xall.shape[0]) for _ in cols], axis=1)
    Pr = C.Problem(D, spec["foot"], spec["e"], cols, perm=pm)
    t0 = time.time()
    best, cache = C.run_gp(Pr, spec["ops"], spec["cap"], seed=spec["seed"])
    graded = []
    for z, (s_, t) in sorted(best.items()):
        g = Pr.grade(t)
        g["surrogate"] = s_
        graded.append(g)
    hs = np.array([int(k, 16) for k in cache.keys()], dtype=np.uint64)
    np.save(os.path.join(WORK, "hash_" + tag + ".npy"), hs)
    json.dump(dict(spec=spec, members=len(cache), graded=graded, secs=time.time() - t0),
              open(fn + ".tmp", "w"), default=float)
    os.replace(fn + ".tmp", fn)
    return tag, len(cache)


def grid(kind):
    cols = clean_cols()
    specs = []
    if kind == "search":
        for f, e, ops, cap, seed in itertools.product(C.FOOTS, (1, 2, 3), ("O1", "O2", "O3"), (5, 10, 15, 20, 25),
                                                      (0, 1, 2)):
            specs.append(dict(tag=f"S_{f}_E{e}_{ops}_c{cap}_s{seed}", foot=f, e=e, ops=ops, cap=cap, seed=seed,
                              cols=cols))
    elif kind == "dfg":
        for f, e, cap, seed in itertools.product(C.FOOTS, (1, 2, 3), (10, 15, 20, 25), (0, 1)):
            specs.append(dict(tag=f"DFG_{f}_E{e}_O2_c{cap}_s{seed}", foot=f, e=e, ops="O2", cap=cap, seed=seed,
                              cols=list(range(len(C.FEATS_ALL)))))
    else:
        for f, nl, rep, e, cap in itertools.product(C.FOOTS, ("N1", "N2"), range(6), (1, 2, 3), (10, 20)):
            specs.append(dict(tag=f"{nl}_{f}_r{rep}_E{e}_O2_c{cap}_s0", foot=f, e=e, ops="O2", cap=cap, seed=0,
                              cols=cols, null=nl, rep=rep))
    return specs


def run_pool(kind, nproc):
    import multiprocessing as mp
    GD["D"] = C.Data()
    specs = grid(kind)
    todo = [s for s in specs if not os.path.exists(os.path.join(PARTS, s["tag"] + ".json"))]
    print(f"{kind}: {len(specs)} parts, {len(todo)} to run, {nproc} workers", flush=True)
    ctx = mp.get_context("fork")
    with ctx.Pool(nproc, initializer=_init) as pool:
        def stop(*_):
            pool.terminate(); sys.exit(1)
        signal.signal(signal.SIGTERM, stop)
        for i, (tag, n) in enumerate(pool.imap_unordered(task, todo)):
            print(f"  [{i + 1}/{len(todo)}] {tag} members {n}", flush=True)


# ------------------------------------------------------------------ report
def load_parts():
    import glob
    out = []
    for fn in sorted(glob.glob(os.path.join(PARTS, "*.json"))):
        out.append(json.load(open(fn)))
    return out


def uniq(parts):
    """unique graded members, keyed (entry, expression); keeps the first grade (grades are deterministic)"""
    U = {}
    for p in parts:
        e = p["spec"]["e"]
        for g in p["graded"]:
            if "error" in g:
                continue
            U.setdefault((e, g["expr"]), dict(g, entry=e, tag=p["spec"]["tag"]))
    return U


def members(parts):
    hs = []
    n_py = 0
    for p in parts:
        t = p["spec"]["tag"]
        h = os.path.join(WORK, "hash_" + t + ".npy")
        if os.path.exists(h):
            hs.append(np.load(h).astype(np.uint64) ^ np.uint64(p["spec"]["e"]))   # entry is part of the member
        else:
            n_py += p["members"]
    tot = sum(p["members"] for p in parts)
    un = len(np.unique(np.concatenate(hs))) if hs else 0
    return tot, un + n_py


def summarize(U, lab):
    gs = list(U.values())
    r = dict(n=len(gs))
    r["survivors"] = [g for g in gs if g["SURVIVES"]]
    for k in ("1.5", "2", "3"):
        r["at_" + k] = sum(1 for g in gs if g["ladder"][k]["all"])
    held = [g for g in gs if g["ladder"]["1"]["A4"] and g["ladder"]["1"]["A3b"]]
    held6 = [g for g in held if g["ladder"]["1"]["A6"] and g["ladder"]["1"]["A5"]]
    r["best_held"] = max(held, key=lambda g: g["hud_after"]) if held else None
    r["best_held6"] = max(held6, key=lambda g: g["hud_after"]) if held6 else None
    a7 = [g for g in gs if g["ladder"]["1"]["A7"]]
    r["n_A7"] = len(a7)
    r["fail_given_A7"] = {c: sum(1 for g in a7 if not g["ladder"]["1"][c])
                          for c in ("A1", "A2", "A3", "A3b", "A4", "A5", "A6")}
    r["best_rms_A7"] = min(a7, key=lambda g: g["rms"]) if a7 else None
    return r


def gline(g):
    if g is None:
        return "none"
    return (f"E{g['entry']} HUD {g['hud_after']:+.3f} rms {g['rms']:.4f} ups {g['ups']:.2f} AUC {g['auc']:.2f} "
            f"sep {g['sep']:+.2f} faint {g['med']['faint']:+.3f} wmin {g['wmin']:.2f} nC {g['nconst']} "
            f"fails {','.join(g['fails']) or '-'} :: {g['expr'][:110]}")


def report():
    import csv
    P(HEAD)
    leakr = json.load(open(CLEAN_FILE)); ctl = json.load(open(os.path.join(HERE, "srf2_controls.json")))
    P(f"leak test: cleaned features {leakr['clean_feats']} (L1 AUC {leakr['L1_clean']:.3f}); "
      f"LEAK-LIMITED by L2: {leakr['leak_limited']}; controls all pass: {ctl['all_pass']}")
    parts = load_parts()
    RES = dict(foot={})
    rows_csv = []
    for f in C.FOOTS:
        P("\n" + "=" * 110 + f"\n[{f}]")
        main = [p for p in parts if p["spec"]["foot"] == f and (p["spec"]["tag"].startswith("S_")
                                                                 or p["spec"]["tag"].startswith("PYSR_"))]
        gp_only = [p for p in main if p["spec"]["tag"].startswith("S_")]
        py = [p for p in main if p["spec"]["tag"].startswith("PYSR_")]
        tot, un = members(main)
        U = uniq(main)
        sm = summarize(U, "main")
        P(f"  full search: {len(gp_only)} GP runs + {len(py)} PySR runs; members tried {tot} "
          f"(distinct {un}); graded in full {sm['n']} distinct")
        P(f"  SURVIVE at the frozen tolerances: {len(sm['survivors'])}")
        for g in sm["survivors"][:20]:
            P("    " + gline(g))
        P(f"  ladder (diagnostic, never a pass): would pass all at k = 1.5: {sm['at_1.5']}, k = 2: {sm['at_2']}, "
          f"k = 3: {sm['at_3']}")
        P(f"  reach A7 (HUD median >= -0.10): {sm['n_A7']}; of these failing each line: {sm['fail_given_A7']}")
        P(f"  best HUD median with A4 and A3b held: {gline(sm['best_held'])}")
        P(f"  ... also A5 and A6 held:               {gline(sm['best_held6'])}")
        P(f"  lowest G10a rms among A7-reaching:      {gline(sm['best_rms_A7'])}")
        per = {}
        for e in (1, 2, 3):
            Ue = {k: v for k, v in U.items() if k[0] == e}
            se = summarize(Ue, "e")
            per[e] = dict(n=se["n"], surv=len(se["survivors"]), at2=se["at_2"],
                          best_held=se["best_held"]["hud_after"] if se["best_held"] else None,
                          best_held6=se["best_held6"]["hud_after"] if se["best_held6"] else None)
            P(f"   E{e}: graded {se['n']}, survive {len(se['survivors'])}, pass at k=2 {se['at_2']}, best HUD with "
              f"A4+A3b held {per[e]['best_held']}, +A5+A6 {per[e]['best_held6']}")
        # how the k-ladder is crossed: which lines does the k = 2 set still fail at k = 1
        if py:
            Upy = uniq(py); spy = summarize(Upy, "py")
            P(f"  PySR leg alone: graded {spy['n']}, survive {len(spy['survivors'])}; best held "
              f"{gline(spy['best_held'])}")
        # nulls
        nres = {}
        matched = [p for p in gp_only if p["spec"]["ops"] == "O2" and p["spec"]["cap"] in (10, 20)
                   and p["spec"]["seed"] == 0]
        sr = summarize(uniq(matched), "m")
        P(f"  matched real grid (E1-3 x O2 x caps 10, 20 x seed 0): survivors {len(sr['survivors'])}, "
          f"k=2 {sr['at_2']}, best held {sr['best_held']['hud_after'] if sr['best_held'] else None}")
        for nl in ("N1", "N2"):
            per_rep = []
            for rep in range(6):
                pr = [p for p in parts if p["spec"]["tag"].startswith(f"{nl}_{f}_r{rep}_")]
                if not pr:
                    continue
                s_ = summarize(uniq(pr), nl)
                per_rep.append(dict(surv=len(s_["survivors"]), at2=s_["at_2"],
                                    best=s_["best_held"]["hud_after"] if s_["best_held"] else None,
                                    members=sum(p["members"] for p in pr)))
            if per_rep:
                ms = float(np.mean([x["surv"] for x in per_rep])); m2 = float(np.mean([x["at2"] for x in per_rep]))
                bb = [x["best"] for x in per_rep if x["best"] is not None]
                nres[nl] = dict(reps=per_rep, mean_surv=ms, mean_at2=m2)
                P(f"  null {nl} ({len(per_rep)} reps): survivors per rep {[x['surv'] for x in per_rep]} (mean {ms:.2f}); "
                  f"k=2 {[x['at2'] for x in per_rep]}; best held HUD {['%+.3f' % b for b in bb]}")
                P(f"    surplus (matched real minus null mean): survivors {len(sr['survivors']) - ms:+.2f}, "
                  f"k=2 {sr['at_2'] - m2:+.2f}")
        # diagnostic with fg (D1)
        dfg = [p for p in parts if p["spec"]["tag"].startswith(f"DFG_{f}_")]
        if dfg:
            sd = summarize(uniq(dfg), "dfg")
            P(f"  DIAGNOSTIC D1 (all 8 features incl. fg; never sets the word): {len(dfg)} runs, graded {sd['n']}, "
              f"survive {len(sd['survivors'])}, k=2 {sd['at_2']}")
            P(f"    best held: {gline(sd['best_held'])}")
            P(f"    +A5+A6:    {gline(sd['best_held6'])}")
            for g in sd["survivors"][:10]:
                P("    survivor (with fg): " + gline(g))
        word = ("LEAK-LIMITED" if leakr["leak_limited"] else
                ("NO VERDICT" if not ctl["all_pass"] else
                 ("SPEED-FREE SURVIVOR" if sm["survivors"] else "NO SPEED-FREE SURVIVOR")))
        P(f"  WORD [{f}]: {word}")
        RES["foot"][f] = dict(word=word, members=tot, members_distinct=un, graded=sm["n"],
                              survivors=len(sm["survivors"]), at=dict(k15=sm["at_1.5"], k2=sm["at_2"], k3=sm["at_3"]),
                              n_A7=sm["n_A7"], fail_given_A7=sm["fail_given_A7"], best_held=sm["best_held"],
                              best_held6=sm["best_held6"], best_rms_A7=sm["best_rms_A7"], per_entry=per,
                              matched=dict(surv=len(sr["survivors"]), at2=sr["at_2"]), nulls=nres,
                              dfg=dict(graded=sd["n"], surv=len(sd["survivors"]), at2=sd["at_2"],
                                       best_held=sd["best_held"], best_held6=sd["best_held6"]) if dfg else None)
        for (e, ex), g in U.items():
            rows_csv.append(dict(foot=f, entry=e, expr=ex, size=g["size"], nconst=g["nconst"], hud_after=g["hud_after"],
                                 rms=g["rms"], ups=g["ups"], auc=g["auc"], sep=g["sep"], faint=g["med"]["faint"],
                                 all=g["med"]["all"], wmin=g["wmin"], fails=";".join(g["fails"]),
                                 k15=g["ladder"]["1.5"]["all"], k2=g["ladder"]["2"]["all"], k3=g["ladder"]["3"]["all"],
                                 SURVIVES=g["SURVIVES"], tag=g["tag"]))
    P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing; G10c stays FAILS / FAILS.")
    json.dump(RES, open(os.path.join(HERE, "srf2_main.json"), "w"), indent=1, default=float)
    with open(os.path.join(HERE, "front_graded.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_csv[0].keys()))
        w.writeheader(); w.writerows(rows_csv)
    save("srf2_main.out")


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--mutate" in a:
        P(HEAD + "; MUTATE: the whole chain built with a0 x 10")
        D = C.Data(mut=True)
        ok = k0(D, " (MUTATE)")
        P("MUTATE: " + ("K0 PASSED -> MUTATE DOES NOT BITE (control broken)" if ok else
                        "K0 FAILED as required -> NO VERDICT; MUTATE BITES"))
        save("srf2_MUTATE.out")
    elif a and a[0] == "leak":
        leak(C.Data())
    elif a and a[0] == "controls":
        controls(C.Data())
    elif a and a[0] in ("search", "nulls", "dfg"):
        run_pool(a[0], int(a[1]) if len(a) > 1 else 6)
    elif a and a[0] == "report":
        report()
