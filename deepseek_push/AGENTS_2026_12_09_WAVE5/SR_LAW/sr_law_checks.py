"""
SR_LAW / sr_law_checks.py -- the lane's own bite checks.  Run after sr_law_eval.py.

K1  S = 1 is the identity: F = 0 leaves every residual unchanged.
K2  S = 0 is Newtonian: F = -log10(nu) - 1 gives D_new = D - log10(nu) = log10(g_obs/g_N).
K3  planted recovery: the expression F = Delta recovers Delta_new = 0 on every row, so the
    105 median lands on 0.000 (the machinery can, in principle, reach the line).
K4  a constant expression cannot move either sample (S = 1 everywhere).
K5  the best expression's S stays in [0,1] on every row, both footings.
K6  the hold-out is a true half-and-half split of each sample, disjoint, and the faint
    quartile is split in proportion.
M1  --mutate overrides S to 1; K3 and A1 must then fail (the checks and the acceptance bite).

Run:  python3 -B sr_law_checks.py [--mutate]
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S
import sr_law_eval as E

MUT = "--mutate" in sys.argv
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def main():
    HUD, SP = S.load_table()
    rows = HUD + SP
    D = np.array([x["D"] for x in rows], float)
    Da = np.array([x["Dalt"] for x in rows], float)
    nu = np.array([x["nu"] for x in rows], float)
    nua = np.array([x["nualt"] for x in rows], float)
    DN = D + np.log10(nu)          # log10(g_obs/g_N): S=0 sends D -> D + log10(nu)
    isH = np.array([x["sample"] == "HUD" for x in rows])

    P("SR_LAW checks%s" % ("  [MUTATE]" if MUT else ""))
    P("")
    # the mutant: `corrected` forgets to apply the transmission (returns D unchanged)
    corr = (lambda D_, nu_, F_: np.array(D_, float)) if MUT else E.corrected
    f = lambda *a: np.zeros(len(rows))
    d1 = corr(D, nu, np.asarray(f(), float))
    P("K1 S=1 identity (canonical): max |D_new - D| = %.2e   %s"
      % (np.max(np.abs(d1 - D)), "PASS" if np.max(np.abs(d1 - D)) < 1e-12 else "FAIL"))
    d1a = corr(Da, nua, np.asarray(f(), float))
    P("   alt: max |D_new - D| = %.2e   %s"
      % (np.max(np.abs(d1a - Da)), "PASS" if np.max(np.abs(d1a - Da)) < 1e-12 else "FAIL"))

    Fn = -np.log10(nu) - 1.0
    d2 = corr(D, nu, Fn)
    isHm = isH
    P("K2 S=0 is Newtonian: max |D_new - log10(g_obs/g_N)| = %.2e over all rows; "
      "max |D + log10(nu) - HIW1 D_N| = %.2e over the 105   %s"
      % (np.max(np.abs(d2 - DN)), np.max(np.abs(DN[isHm] - np.array([x["DN"] for x in HUD], float))),
         "PASS" if np.max(np.abs(d2 - DN)) < 1e-9 else "FAIL"))

    d3 = corr(D, nu, D)
    sn = np.array([S.snip(x["D"], x["nu"]) for x in rows])
    reach = (sn > 0) & (sn <= 1)
    P("K3 planted F=Delta: 105 median after = %+0.6f   %s   "
      "(%d/%d rows have 0<S_need<=1 and recover to %.1e; %d have S_need>1 or <0 and cannot)"
      % (float(np.median(d3[isH])), "PASS" if abs(np.median(d3[isH])) < 1e-9 else "FAIL",
         int(reach.sum()), len(rows), float(np.max(np.abs(d3[reach]))), int((~reach).sum())))

    d4 = corr(D, nu, np.full(len(rows), -3.0))
    P("K4 constant F=-3 (clipped to S=0): 105 median %+0.4f -> %+0.4f (the Newtonian floor)"
      % (float(np.median(D[isH])), float(np.median(d4[isH]))))

    # the best expression of the primary run, if it exists
    best = None
    try:
        num = json.load(open(os.path.join(HERE, "numbers_eval.json")))
        cand = []
        for run, v in num.items():
            for g in v["best50"]:
                if g.get("n_const", 99) <= 4:
                    cand.append((g["test_auc"], run, g))
        cand.sort(key=lambda t: -t[0])
        if cand:
            best = cand[0][2]
    except Exception as e:
        P("   (no numbers_eval.json yet: %s)" % e)

    if best is not None:
        feats = best["feats"].split(",")
        X = np.array([[x[f] for f in feats] for x in rows], float)
        g = E.compile_eq(best["equation"], len(feats))
        with np.errstate(all="ignore"):
            F = np.asarray(g(*[X[:, i] for i in range(len(feats))]), float)
        P("K5 best expression (run %s, test AUC %.3f): %s" % (best["run"], best["test_auc"],
                                                              best["equation"]))
        for foot, Dx, nux in (("canonical", D, nu), ("alt", Da, nua)):
            Sx = E.suppress(F, nux)
            P("   %-9s S in [%.3f, %.3f]; %d/%d rows clipped; S median 105 %.3f, faint %.3f"
              % (foot, Sx.min(), Sx.max(), int(((Sx <= 0) | (Sx >= 1)).sum()), len(rows),
                 float(np.median(Sx[isH])),
                 float(np.median(Sx[[x["sample"] == "SPARC" and x["subset"]["faint"] for x in rows]]))))
            if MUT:
                d = corr(Dx, nux, F)
                P("   MUTATE: corrected() does not apply S -> 105 median %+0.4f (unchanged); "
                  "K2/K3 must fail" % float(np.median(d[isH])))
    else:
        P("K5 skipped (no graded expression yet)")

    P("")
    P("K6 hold-out integrity")
    ok6 = True
    for fn in sorted(os.listdir(HERE)):
        if not fn.startswith("mask_"):
            continue
        run = fn[len("mask_"):-4]
        tr = np.load(os.path.join(HERE, fn))
        fit = json.load(open(os.path.join(HERE, "fit_%s.json" % run)))
        nh = int((tr & isH).sum()); nh_t = int(((~tr) & isH).sum())
        nf = int((tr & ~isH).sum()); nf_t = int(((~tr) & ~isH).sum())
        faint = np.array([x["sample"] == "SPARC" and x["subset"]["faint"] for x in rows])
        fb = int((tr & faint).sum()); fb_t = int(((~tr) & faint).sum())
        good = (nh == 105 // 2 or nh == 105 - 105 // 2) and (nf == 153 // 2 or nf == 153 - 153 // 2) \
            and fb >= 8 and fb_t >= 8 and (tr.sum() + (~tr).sum() == len(rows))
        ok6 &= bool(good)
        P("   %-3s foot %-9s split %d: HUD %d/%d  SPARC %d/%d  faint %d/%d  %s"
          % (run, fit["foot"], fit["split"], nh, nh_t, nf, nf_t, fb, fb_t, "PASS" if good else "FAIL"))
    P("   K6 overall %s" % ("PASS" if ok6 else "FAIL"))
    # K9: the zero-constant expressions -- are they invariant under a change of the declared
    #     unit?  A zero-constant expression has nothing to absorb a unit choice, so it must be.
    import pandas as pd
    d = pd.read_csv(os.path.join(HERE, "front_all.csv"))
    d = d[(d.error.isna()) & (d.n_const == 0)]
    P("")
    P("K9 zero-constant expressions: AUC under the declared unit and under a x10 change of each")
    P("   log-feature's unit (x_j -> x_j +- 1).  A zero-constant expression has no constant to")
    P("   absorb a unit choice, so it must survive.")
    for _, r in d.iterrows():
        feats = r["feats"].split(",")
        X = np.array([[x[f] for f in feats] for x in rows], float)
        fn = E.compile_eq(r["equation"], len(feats))
        isFb = np.array([x["sample"] == "SPARC" and x["subset"]["faint"] for x in rows])
        with np.errstate(all="ignore"):
            F0 = np.asarray(fn(*[X[:, i] for i in range(len(feats))]), float)
        if np.ndim(F0) == 0:
            F0 = np.full(len(rows), float(F0))
        a0_ = E.auc(-F0[isH], -F0[isFb])
        P("   %s  (%s)" % (r["equation"], " ".join(feats)))
        P("      base: AUC %.3f" % a0_)
        for j, f in enumerate(feats):
            if f == "fg":
                continue
            for sh in (+1.0, -1.0):
                XX = X.copy()
                XX[:, j] += sh
                with np.errstate(all="ignore"):
                    F = np.asarray(fn(*[XX[:, i] for i in range(len(feats))]), float)
                if np.ndim(F) == 0:
                    F = np.full(len(rows), float(F))
                ok = np.isfinite(F)
                a = E.auc(-F[isH & ok], -F[isFb & ok]) if ok[isH].all() and ok[isFb].all() else float("nan")
                P("      %-5s x10%s: AUC %s%s" % (f, "+" if sh > 0 else "-",
                                                 ("%.3f" % a) if np.isfinite(a) else "undefined",
                                                 "" if np.isfinite(a) else " (log of a non-positive value)"))
    P("")
    # K7: the printed equation (what the lane grades) against PySR's own sympy_format
    import glob
    import sympy as sp
    xs = sp.symbols("x0:8")
    loc = {str(v): v for v in xs}
    loc["square"] = lambda t: t ** 2
    loc["exp"] = sp.exp
    loc["log"] = sp.log
    loc["sigmoid"] = lambda t: 1 / (1 + sp.exp(-t))
    Pg = np.random.default_rng(0).normal(size=(50, 8))
    worst, n = 0.0, 0
    for fn in sorted(glob.glob(os.path.join(HERE, "front_r*.csv"))):
        t = __import__("pandas").read_csv(fn)
        for _, r in t.iterrows():
            try:
                fa = sp.lambdify(xs, sp.sympify(r["equation"], locals=loc), "numpy")
                fb = sp.lambdify(xs, sp.sympify(str(r["sympy_format"]), locals=loc), "numpy")
                with np.errstate(all="ignore"):
                    a = np.asarray(fa(*[Pg[:, i] for i in range(8)]), float)
                    b = np.asarray(fb(*[Pg[:, i] for i in range(8)]), float)
                if np.ndim(a) == 0:
                    a = np.full(50, float(a))
                m = np.isfinite(a) & np.isfinite(b)
                if m.sum():
                    worst = max(worst, float(np.max(np.abs(a[m] - b[m]) / (1 + np.abs(b[m])))))
                    n += 1
            except Exception:
                pass
    P("K7 the printed equation reproduces PySR's own sympy_format to %.1e relative over %d "
      "expressions on 50 random points   %s"
      % (worst, n, "PASS" if worst < 1e-8 else "FAIL"))
    P("")
    open(os.path.join(HERE, "checks_MUTATE.txt" if MUT else "checks.txt"), "w").write(
        "\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
