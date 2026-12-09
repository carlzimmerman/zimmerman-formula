#!/usr/bin/env python3
"""
HLD1 runner.  Criteria: FROZEN_CRITERIA.md (committed alone first).

  python3 -B hld1.py controls            -> hld1_controls.out / .json, holdout_rows.csv
  python3 -B hld1.py controls --mutate   -> hld1_MUTATE.out   (a0 x 10: K0 must fail -> NO VERDICT)
  python3 -B hld1.py run                 -> hld1_main.out / .json, holdout_graded.csv  (SRF2 survivors, MUT1 keys)

No network.  Footings never pooled.  Adopts nothing; G10c stays FAILS / FAILS.  kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, re, csv, json, math
import numpy as np
import hld1_core as M

HERE = M.HERE
C, K = M.C, M.K
FEATS = M.FEATS
MUT = "--mutate" in sys.argv
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def save(name, obj=None):
    open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\n")
    if obj is not None:
        json.dump(obj, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float)


BASE = {"canonical": dict(FRIDA=-0.346, COMA=+0.315, TDG=-0.629, MCQ=-0.238, FRIDA_REC=-0.395),
        "alt": dict(FRIDA=-0.384, COMA=+0.275, TDG=-0.666, MCQ=-0.273, FRIDA_REC=-0.433)}


# ------------------------------------------------------------------ expression parsing (srf2_core.show format)
def _exp(a):
    return np.exp(np.clip(a, -50, 50))


def _log(a):
    return np.log(np.abs(a))


NS = {"_exp": _exp, "_log": _log, "np": np}


def compile_expr(expr):
    s = expr.strip()
    m = re.search(r"\s*\[x_i = ([^\]]+)\]\s*$", s)          # PySR form: x0..x5 with the column names listed
    if m:
        names = [t.strip() for t in m.group(1).split(",")]
        s = s[:m.start()]
        s = re.sub(r"\bx(\d+)\b", lambda q: names[int(q.group(1))], s)
    for fn, rep in (("exp", "_exp"), ("log", "_log"), ("sq", "np.square"), ("tanh", "np.tanh"), ("min", "np.minimum"),
                    ("max", "np.maximum")):
        s = re.sub(r"\b%s\(" % fn, rep + "(", s)
    used = []
    for i, f in sorted(enumerate(FEATS), key=lambda t: -len(t[1])):
        if re.search(r"\b%s\b" % f, s):
            used.append(i)
        s = re.sub(r"\b%s\b" % f, "X[:, %d]" % i, s)
    code = compile(s, "<expr>", "eval")

    def fn(X):
        with np.errstate(all="ignore"):
            v = eval(code, NS, {"X": X})
        return np.broadcast_to(np.asarray(v, float), (X.shape[0],)).copy()
    return fn, sorted(used)


# ------------------------------------------------------------------ training-side features (SRF2's recipe)
def train_side(foot):
    import srdata as S
    HUD, _ = S.load_table()
    hraw = {r["name"]: r for r in K.load_huds()}
    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    XH = np.array([[C.feats_of(hraw[x["name"]]["Mstar"], hraw[x["name"]]["Mgas"], hraw[x["name"]]["rh"],
                               10 ** hraw[x["name"]]["logMHI"])[f] for f in FEATS] for x in HUD])
    DH = np.array([x[Dk] for x in HUD]); nuH = np.array([x[nk] for x in HUD])
    XS = []
    for r in K.load_sparc(require_lowq=False):
        if r["Reff"] <= 0 or r["MHI"] <= 0 or r["L36"] <= 0:
            continue
        ft = C.feats_of(0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9, r["Reff"], r["MHI"] * 1e9)
        XS.append([ft[f] for f in FEATS])
    return XH, DH, nuH, np.array(XS)


def auc(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.mean([(np.sum(x > b) + 0.5 * np.sum(x == b)) / len(b) for x in a]))


def spearman(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1]) if len(a) > 2 and np.std(ra) > 0 and np.std(rb) > 0 else float("nan")


def physics_or_label(fn, entry, used, TR, S, res):
    XH, _, _, XS = TR
    lift = lambda X: -np.clip(fn(X), -3.0, 0.0)
    lh, ls = lift(XH), lift(XS)
    ok = np.isfinite(ls)
    A = auc(lh[np.isfinite(lh)], ls[ok])
    frac_sp = float(np.mean(ls[ok] >= 0.1))
    hmed = float(np.median(lh[np.isfinite(lh)]))
    label = A >= 0.95 and frac_sp < 0.05 and hmed >= 0.3
    # hold-out ranking over all tested word sets
    sh, negD = [], []
    for k in res["tested"]:
        rows = S[k]
        X = np.array([r["x"] for r in rows], float)
        keep = np.all(np.isfinite(X[:, used]), axis=1) if used else np.ones(len(rows), bool)
        Xo = np.where(np.isfinite(X), X, 0.0)[keep]
        F = fn(Xo)
        rr = [r for r, k_ in zip(rows, keep) if k_]
        fin = np.isfinite(F)
        nu = np.array([r["nu"] for r in rr])[fin]; y = np.array([r["y"] for r in rr])[fin]
        sh += list(C.dshift(nu, y, F[fin], entry)); negD += list(-np.array([r["D"] for r in rr])[fin])
    rho = spearman(np.array(sh), np.array(negD)) if sh else float("nan")
    phys = res["word"] == "HOLD-OUT SURVIVOR" and rho >= 0.3 and frac_sp >= 0.05
    word = "UNCLEAR" if (label == phys) else ("LOOKS LIKE A LABEL" if label else "LOOKS LIKE PHYSICS")
    rs = spearman(ls[ok], XS[ok, FEATS.index("lsig")]); rf = spearman(ls[ok], XS[ok, FEATS.index("fg")])
    return dict(word=word, auc=A, frac_sparc=frac_sp, hud_med_lift=hmed, rho_holdout=rho, rho_sp_lsig=rs, rho_sp_fg=rf)


def fmt_set(k, g):
    if not g["testable"]:
        return f"{k}: NOT TESTABLE ({g['why']})"
    return (f"{k}: {'PASS' if g['PASS'] else 'FAIL'} n {g['n']} medD {g['med0']:+.3f} -> {g['med1']:+.3f} "
            f"[{g['ci1'][0]:+.3f},{g['ci1'][1]:+.3f}] med|D| {g['mad0']:.3f}->{g['mad1']:.3f} wrong {g['nwrong']} "
            f"H1{'Y' if g['H1'] else 'n'}H2{'Y' if g['H2'] else 'n'}H3{'Y' if g['H3'] else 'n'}"
            f"{' need' if g['need'] else ''}")


# ------------------------------------------------------------------ controls
def controls():
    RES = dict(mutate=MUT, foot={})
    P(f"HLD1 controls{' MUTATE (a0 x 10)' if MUT else ''}")
    rows_csv = []
    for foot in M.FOOTS:
        S = M.build(foot, MUT)
        P(f"\n== footing {foot}")
        k0 = True
        zero = lambda X: np.zeros(X.shape[0])
        for k in list(M.SETS_WORD) + ["FRIDA_REC"]:
            D = np.array([r["D"] for r in S[k]])
            g = M.grade_set(S[k], zero, 1, used=[])
            md = float(np.median(D))
            ok = abs(md - BASE[foot][k]) < 1e-3 + 5e-4 and g["testable"] and abs(g["shift_med"]) < 1e-12
            k0 &= ok
            P(f"  K0 {k:9s} median D {md:+.4f} (frozen {BASE[foot][k]:+.3f}) F=0 shift {g['shift_med']:.1e}  "
              f"{'PASS' if ok else 'FAIL'}")
            if not MUT:
                for r in S[k]:
                    rows_csv.append(dict(foot=foot, set=k, name=r["name"], D="%.4f" % r["D"], sig="%.3f" % r["sig"],
                                         y="%.5f" % r["y"], nu="%.4f" % r["nu"], r_kpc="%.3f" % r.get("r_kpc", float("nan")),
                                         **{f: ("%.4f" % v if np.isfinite(v) else "") for f, v in zip(FEATS, r["x"])}))
        res = dict(K0=bool(k0))
        # K1 planted terms
        k1 = True
        plants = [("fg sigmoid", lambda X: -0.6 / (1 + np.exp(-(X[:, 2] - 0.6) / 0.08)), [2]),
                  ("lsig sigmoid", lambda X: -0.5 / (1 + np.exp(X[:, 4] / 0.25)), [4])]
        rng = np.random.default_rng(11)
        for nm, Ft, used in plants:
            Sf = {}
            for k in M.SETS_WORD:
                rr = []
                for r in S[k]:
                    X = np.array([r["x"]], float)
                    if np.all(np.isfinite(X[0, used])):
                        st = float(C.dshift(np.array([r["nu"]]), np.array([r["y"]]), Ft(np.where(np.isfinite(X), X, 0)), 1)[0])
                    else:
                        st = 0.0
                    rr.append(dict(r, D=-st + rng.normal(0, r["sig"])))
                Sf[k] = rr
            gt = M.grade_formula(Sf, Ft, 1, used)
            g0 = M.grade_formula(Sf, lambda X: np.zeros(X.shape[0]), 1, [])
            ok = gt["word"] == "HOLD-OUT SURVIVOR" and g0["word"] == "FAILS HOLD-OUT"
            k1 &= ok
            P(f"  K1 plant {nm}: true F -> {gt['word']}, F=0 -> {g0['word']}  {'PASS' if ok else 'FAIL'}")
            for k in M.SETS_WORD:
                P("      true: " + fmt_set(k, gt["sets"][k]))
        res["K1"] = bool(k1)
        # K2 teeth
        ind = lambda X: np.where(X[:, 2] > 0.7, -0.6, 0.0)
        g2 = M.grade_formula(S, ind, 1, [2])
        ok2 = g2["word"] == "FAILS HOLD-OUT"
        P(f"  K2 HUD indicator 'fg > 0.7 -> F = -0.6 (E1)': {g2['word']}  {'PASS (test has teeth)' if ok2 else 'FAIL (no teeth)'}")
        for k in M.SETS_WORD:
            P("      " + fmt_set(k, g2["sets"][k]))
        gc = M.grade_formula(S, lambda X: np.full(X.shape[0], -0.6), 1, [])
        P(f"  (beside) constant F = -0.6 (E1): {gc['word']}")
        for k in M.SETS_WORD:
            P("      " + fmt_set(k, gc["sets"][k]))
        res["K2"] = bool(ok2)
        res["all_pass"] = bool(k0 and k1 and ok2)
        P(f"  controls K0 K1 K2 on {foot}: {'ALL PASS' if res['all_pass'] else 'FAILED -> NO VERDICT'}")
        RES["foot"][foot] = res
    if MUT:
        P("\nMUTATE: " + ("NO VERDICT (K0 failed as it must)" if not all(RES["foot"][f]["K0"] for f in M.FOOTS)
                          else "K0 PASSED UNDER a0 x 10 -> the chain is not sensitive: FAIL"))
        save("hld1_MUTATE")
        return
    with open(os.path.join(HERE, "holdout_rows.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_csv[0].keys()))
        w.writeheader(); w.writerows(rows_csv)
    save("hld1_controls", RES)


# ------------------------------------------------------------------ the run
def run():
    SRF = M.SRF2
    ctl = json.load(open(os.path.join(HERE, "hld1_controls.json")))
    rows = list(csv.DictReader(open(os.path.join(SRF, "front_graded.csv"))))
    surv = [r for r in rows if r["SURVIVES"] == "True"]
    red = {}
    fn_red = os.path.join(SRF, "survivors.csv")
    if os.path.exists(fn_red):
        for r in csv.DictReader(open(fn_red)):
            red[(r["foot"], r["entry"], r["expr"])] = r["RED_TEAM_SURVIVOR"]
    # D1 diagnostic survivors (with fg): front_graded.csv does not carry them; srf2_main.out prints the first ten per
    # footing as "survivor (with fg): E<e> HUD <h> ... :: <expr>".  Those are the ones on disk; they never set the word.
    foot_now = "canonical"
    for ln in open(os.path.join(SRF, "srf2_main.out")):
        if "WORD [canonical]" in ln:
            foot_now = "alt"
        m = re.search(r"survivor \(with fg\): E(\d) HUD ([+-][0-9.]+) .* nC (\d+) .*:: (.+)$", ln)
        if m:
            ex = m.group(4).strip()
            sz = len(re.findall(r"\b(?:lmb|lms|fg|lrh|lsig|lsigs|lgk|lq)\b|(?<![\w.])\d+\.?\d*|[+*/]|(?<=\s)-(?=\s)|\b(?:exp|log|sq|tanh|min|max)\(", ex))
            surv.append(dict(foot=foot_now, entry=m.group(1), hud_after=m.group(2), expr=ex, size=str(sz),
                             nconst=m.group(3), tag="DFG_printed", SURVIVES="True", hud_tol="1.5e-3"))
    import srdata as Sd  # noqa: F401  (path set by srf2_core)
    P(f"HLD1 run: SRF2 front_graded.csv rows {len(rows)}, frozen survivors {len(surv)} "
      f"(canonical {sum(r['foot'] == 'canonical' for r in surv)}, alt {sum(r['foot'] == 'alt' for r in surv)})")
    RES = dict(foot={}); out_csv = []
    for foot in M.FOOTS:
        P(f"\n== footing {foot}  (controls {'ALL PASS' if ctl['foot'][foot]['all_pass'] else 'FAILED'})")
        S = M.build(foot)
        TR = train_side(foot)
        XH, DH, nuH, _ = TR
        yH = C.y_of_nu(nuH)
        graded = []
        for r in [r for r in surv if r["foot"] == foot]:
            e = int(r["entry"]); dfg = r["tag"].startswith("DFG_")
            try:
                fn, used = compile_expr(r["expr"])
                F = fn(XH)
                hud = float(np.median(DH + C.dshift(nuH, yH, F, e)))
                k3 = abs(hud - float(r["hud_after"])) < float(r.get("hud_tol", "1e-3"))
            except Exception as ex:   # noqa: BLE001
                k3, hud, fn, used = False, float("nan"), None, []
            if not k3:
                P(f"  PARSE-FAILED E{e} {r['expr'][:90]} (hud {hud:+.4f} vs {r['hud_after']})")
                continue
            g = M.grade_formula(S, fn, e, used)
            pl = physics_or_label(fn, e, used, TR, S, g)
            graded.append(dict(expr=r["expr"], entry=e, size=int(r["size"]), nconst=int(r["nconst"]), dfg=dfg,
                               used=[FEATS[i] for i in used], red=red.get((foot, r["entry"], r["expr"]), "?"),
                               word=g["word"], score=g["score"], tested=g["tested"], sets=g["sets"], pl=pl))
        for grp, lab in ((False, "MAIN SEARCH (sets the word)"), (True, "D1 DIAGNOSTIC with fg (never sets the word)")):
            G = [g for g in graded if g["dfg"] == grp]
            P(f"\n  -- {lab}: {len(G)} survivors run")
            for g in sorted(G, key=lambda g: (g["word"] != "HOLD-OUT SURVIVOR", -len(g["tested"]), g["size"], g["score"])):
                P(f"  [{g['word']}] E{g['entry']} size {g['size']} feats {','.join(g['used'])} red-team {g['red']} "
                  f"score {g['score']:.3f} | {g['pl']['word']} (AUC {g['pl']['auc']:.2f}, SPARC>=0.1 "
                  f"{g['pl']['frac_sparc']:.2f}, HUD lift {g['pl']['hud_med_lift']:.2f}, rho_ho {g['pl']['rho_holdout']:+.2f})")
                P(f"      {g['expr']}")
                for k in M.SETS_WORD:
                    P("        " + fmt_set(k, g["sets"][k]))
            tally = {w: sum(g["word"] == w for g in G) for w in ("HOLD-OUT SURVIVOR", "FAILS HOLD-OUT", "NOT TESTABLE")}
            P(f"  tally {lab.split(' (')[0]}: {tally}")
            hs = [g for g in G if g["word"] == "HOLD-OUT SURVIVOR"]
            win = sorted(hs, key=lambda g: (-len(g["tested"]), g["size"], g["score"], len(g["used"])))[0] if hs else None
            if win:
                P(f"  RANKED WINNER: E{win['entry']} size {win['size']} {win['expr']}  ({win['pl']['word']})")
            if not grp:
                if not ctl["foot"][foot]["all_pass"]:
                    word = "NO VERDICT"
                elif hs:
                    word = "HOLD-OUT SURVIVOR FOUND"
                elif tally["FAILS HOLD-OUT"]:
                    word = "NONE SURVIVES THE HOLD-OUT"
                else:
                    word = "NOT TESTABLE"
                P(f"  WORD [{foot}]: {word}")
                RES["foot"][foot] = dict(word=word, tally=tally, winner=win, n=len(G))
            else:
                RES["foot"][foot + "_dfg"] = dict(tally=tally, winner=win, n=len(G))
        for g in graded:
            out_csv.append(dict(foot=foot, dfg=g["dfg"], entry=g["entry"], size=g["size"], word=g["word"],
                                score="%.4f" % g["score"], tested=";".join(g["tested"]), physics_or_label=g["pl"]["word"],
                                red_team=g["red"], **{k: ("PASS" if g["sets"][k].get("PASS") else
                                                         ("NT" if not g["sets"][k]["testable"] else "FAIL"))
                                                      for k in M.SETS_WORD}, expr=g["expr"]))
    if out_csv:
        with open(os.path.join(HERE, "holdout_graded.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_csv[0].keys()))
            w.writeheader(); w.writerows(out_csv)
    P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing; G10c stays FAILS / FAILS.")
    save("hld1_main", RES)


if __name__ == "__main__":
    if "controls" in sys.argv:
        controls()
    elif "run" in sys.argv:
        run()
    else:
        print(__doc__)
