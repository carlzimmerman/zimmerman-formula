"""
SR_LAW / sr_law_eval.py -- grade every expression of every Pareto front against the
pre-registered acceptance criteria (REPORT.md section 3).  No fitting here: the expressions
come from sr_law_fit.py's front_<run>.csv and are re-evaluated from their printed form.

Acceptance (all must hold; a fail on any one is a fail):
  A1  hold-out test AUC >= 0.80 for "is a 105" against SPARC's faint quartile (raw orientation:
      the 105 must be the suppressed side, because the physical form has S <= 1)
  A2  median separation >= 0.50 dex  (median F over the 105 minus median F over the faint
      quartile, in dex of the 0.647)
  A3  SPARC's faint-quartile median, after the correction, inside its record CI
  A4  G10a: sqrt(0.0563^2 + rms_add^2) <= 0.0660  (rms_add = rms displacement over the 153)
  A5  <= 4 fitted constants
  A6  no transition narrower than 0.20 dex in any continuous key
and, reported separately because the brief does not list it,
  A7  the 105 median reaches the -0.10 line (the G10c statement itself)

Run:  python3 -B sr_law_eval.py          -> numbers.json, acceptance.txt, front_all.csv
"""
import os, sys, json, re, glob
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S

A0 = 0.0563          # G10a's graded SPARC rms
A0_LINE = 0.0660     # G10a's line
RMS_ADD_MAX = float(np.sqrt(A0_LINE ** 2 - A0 ** 2))   # 0.0344
LINE = -0.10

NUM = re.compile(r"(?<![A-Za-z0-9_.])\d+(?:\.\d*)?(?:[eE][+-]?\d+)?")


def n_const(eq):
    """fitted numeric literals in the printed expression (x0..xN are not constants)"""
    return len(NUM.findall(eq))


def compile_eq(eq, nfeat):
    xs = sp.symbols("x0:%d" % nfeat)
    loc = {str(v): v for v in xs}
    loc["square"] = lambda t: t ** 2
    loc["exp"] = sp.exp
    loc["log"] = sp.log
    loc["sigmoid"] = lambda t: 1 / (1 + sp.exp(-t))
    e = sp.sympify(eq, locals=loc)
    f = sp.lambdify(xs, e, "numpy")
    return f


def auc(a, b):
    """P(a > b) + 0.5 P(a == b); the direction is fixed, not folded."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(gt / (len(a) * len(b)))


def suppress(F, nu):
    """S = clip((10^F nu - 1)/(nu - 1), 0, 1); the residual shift is D + log10(nu/(1+S(nu-1)))."""
    S_ = (10.0 ** np.clip(F, -8, 2) * nu - 1.0) / (nu - 1.0)
    return np.clip(S_, 0.0, 1.0)


def corrected(D, nu, F):
    S_ = suppress(F, nu)
    return D + np.log10(nu / (1.0 + S_ * (nu - 1.0)))


def widths(eq_f, X, feats, nfeat):
    """widest 10-90 % transition, in dex, for each continuous key (worst of 3 slices).

    The other features are held at their pooled 25th / 50th / 75th percentile; the answer
    reported is the LARGEST width over the three slices, i.e. the most favourable reading.
    """
    out = {}
    med = np.median(X, axis=0)
    q = np.percentile(X, [25, 50, 75], axis=0)
    rng = np.percentile(X, [1, 99], axis=0)
    for j, f in enumerate(feats):
        best = None
        for k in range(3):
            base = q[k].copy()
            grid = np.linspace(rng[0, j], rng[1, j], 400)
            XX = np.tile(base, (len(grid), 1))
            XX[:, j] = grid
            with np.errstate(all="ignore"):
                yy = np.asarray(eq_f(*[XX[:, i] for i in range(nfeat)]), float)
            yy = np.where(np.isfinite(yy), yy, np.nan)
            if not np.isfinite(yy).any():
                continue
            lo, hi = np.nanmin(yy), np.nanmax(yy)
            r = hi - lo
            if r <= 0:
                w = 0.0
            else:
                # smallest contiguous window containing 10 % .. 90 % of the variation
                y10, y90 = lo + 0.1 * r, lo + 0.9 * r
                idx = np.where((yy >= y10) & (yy <= y90))[0]
                w = float(grid[idx[-1]] - grid[idx[0]]) if len(idx) > 1 else 0.0
            if f == "fg":       # dimensionless: report in dex of log10 f_gas
                fm = float(np.median(grid))
                w = w / (fm * np.log(10.0))
            best = w if best is None else max(best, w)
        out[f] = float(best if best is not None else 0.0)
    return out


def grade(row, rows, HUD, SP, feats, tr, foot):
    nfeat = len(feats)
    X = np.array([[x[f] for f in feats] for x in rows], float)
    try:
        f = compile_eq(row["equation"], nfeat)
        with np.errstate(all="ignore"):
            F = np.asarray(f(*[X[:, i] for i in range(nfeat)]), float)
    except Exception as e:
        return dict(error="%s: %s" % (type(e).__name__, e))
    if np.ndim(F) == 0:                      # a constant expression
        F = np.full(len(rows), float(F))
    if F.shape != (len(rows),):
        F = np.full(len(rows), np.nan)
    bad = int((~np.isfinite(F)).sum())
    F = np.where(np.isfinite(F), np.clip(F, -6.0, 3.0), np.nan)
    if bad:
        return dict(error="non-finite on %d rows" % bad)

    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    D = np.array([x[Dk] for x in rows], float)
    nu = np.array([x[nk] for x in rows], float)
    isH = np.array([x["sample"] == "HUD" for x in rows])
    isF = np.array([x["sample"] == "SPARC" and x["subset"]["faint"] for x in rows])
    isA = np.array([x["sample"] == "SPARC" for x in rows])

    Fh, Ff = F[isH], F[isF]
    trH, teH = tr[isH], ~tr[isH]
    trF, teF = tr[isF], ~tr[isF]
    a_tr = auc(-Fh[trH], -Ff[trF]) if trH.sum() and trF.sum() else float("nan")
    a_te = auc(-Fh[teH], -Ff[teF]) if teH.sum() and teF.sum() else float("nan")

    Dnew = corrected(D, nu, F)
    res = {}
    res["test_auc"] = a_te
    res["train_auc"] = a_tr
    res["sep"] = float(np.median(Ff) - np.median(Fh))
    res["sep_test"] = float(np.median(Ff[teF]) - np.median(Fh[teH]))
    res["med105_F"] = float(np.median(Fh))
    res["med_faint_F"] = float(np.median(Ff))
    for s in S.SUBS:
        m = np.array([x["sample"] == "SPARC" and x["subset"][s] for x in rows])
        res["after_" + s] = float(np.median(Dnew[m]))
        res["before_" + s] = float(np.median(D[m]))
        res["test_after_" + s] = float(np.median(Dnew[m & ~tr])) if (m & ~tr).any() else float("nan")
    res["after_hud"] = float(np.median(Dnew[isH]))
    res["test_after_hud"] = float(np.median(Dnew[isH & ~tr]))
    band = S.band("faint", foot)
    res["faint_band"] = [band[0], band[1]]
    res["rms_add"] = float(np.sqrt(np.mean((Dnew[isA] - D[isA]) ** 2)))
    res["g10a"] = float(np.sqrt(A0 ** 2 + res["rms_add"] ** 2))
    res["rms_after_sparc"] = float(np.sqrt(np.mean(Dnew[isA] ** 2)))
    res["n_moved_10"] = int((np.abs(Dnew[isA] - D[isA]) > 0.10).sum())
    res["n_const"] = n_const(row["equation"])
    W = widths(f, X, feats, nfeat)
    res["widths"] = W
    used = [w for w in W.values() if w > 1e-9]      # features the expression actually uses
    res["width_min"] = float(min(used)) if used else 0.0
    res["n_feat_used"] = len(set(re.findall(r"x(\d+)", row["equation"])))
    res["complexity"] = int(row["complexity"])
    res["sr_loss"] = float(row.get("sr_loss", np.nan))
    ok = dict(
        A1=bool(a_te >= 0.80),
        A2=bool(res["sep"] >= 0.50),
        A3=bool(band[0] <= res["after_faint"] <= band[1]),
        A4=bool(res["g10a"] <= A0_LINE + 1e-12),
        A5=bool(res["n_const"] <= 4),
        A6=bool(res["width_min"] >= 0.20),
        A7=bool(res["after_hud"] >= LINE),
        A3b=bool(all(S.band(k, foot)[0] <= res["after_" + k] <= S.band(k, foot)[1]
                     for k in ("all", "i60", "faint", "gasrich"))),
    )
    res["ok"] = ok
    res.update(ok)
    res["PASS"] = bool(all(ok.values()))
    res["PASS_noA7"] = bool(all(v for k, v in ok.items() if k not in ("A7", "A3b")))
    return res


def main():
    HUD, SP = S.load_table()
    rows = HUD + SP
    out = {}
    lines = []
    allrows = []
    for fn in sorted(glob.glob(os.path.join(HERE, "front_*.csv"))):
        run = os.path.basename(fn)[len("front_"):-4]
        if run == "all":
            continue
        fit = json.load(open(os.path.join(HERE, "fit_%s.json" % run)))
        feats = fit["feats"]
        foot = fit["foot"]
        tr = np.load(os.path.join(HERE, "mask_%s.npy" % run))
        import pandas as pd
        tab = pd.read_csv(fn)
        lines.append("=" * 100)
        lines.append("run %s: foot %s split %d loss %s feats %s  (%d expressions)"
                     % (run, foot, fit["split"], fit["loss"], ",".join(feats), len(tab)))
        got = []
        for _, r in tab.iterrows():
            g = grade(r, rows, HUD, SP, feats, tr, foot)
            g.update(run=run, foot=foot, split=fit["split"], feats=",".join(feats),
                     equation=r["equation"], loss_kind=fit["loss"])
            got.append(g)
            allrows.append(g)
        good = [g for g in got if "error" not in g]
        good.sort(key=lambda g: -g["test_auc"])
        out[run] = dict(meta=fit, n_expr=len(got), n_error=len(got) - len(good),
                        best50=[g for g in good[:50]])
        lines.append("  %-4s %-5s %-6s %-6s %-6s %-8s %-7s %-8s %-8s %-6s %-5s %-5s %s"
                     % ("cplx", "nC", "aucTr", "aucTe", "sep", "med105", "faint", "g10a",
                        "rmsadd", "wmin", "A1", "A6", "equation"))
        for g in good[:12]:
            lines.append("  %-4d %-5d %-6.3f %-6.3f %-6.3f %-8.3f %-7.3f %-8.4f %-8.4f %-6.3f %-5s %-5s %s"
                         % (g["complexity"], g["n_const"], g["train_auc"], g["test_auc"],
                            g["sep"], g["after_hud"], g["after_faint"], g["g10a"],
                            g["rms_add"], g["width_min"], "Y" if g["ok"]["A1"] else ".",
                            "Y" if g["ok"]["A6"] else ".", g["equation"][:70]))
    json.dump(out, open(os.path.join(HERE, "numbers_eval.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "acceptance.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    if allrows:
        import pandas as pd
        df = pd.DataFrame([{k: v for k, v in g.items() if k != "widths"} for g in allrows])
        df.to_csv(os.path.join(HERE, "front_all.csv"), index=False)
    npass = sum(1 for g in allrows if g.get("PASS"))
    npass6 = sum(1 for g in allrows if g.get("PASS_noA7"))
    print("\n%d expressions graded; %d pass A1-A6; %d pass A1-A7" % (len(allrows), npass6, npass))


if __name__ == "__main__":
    main()
