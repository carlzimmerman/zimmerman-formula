"""
SR_LAW / sr_detail.py -- the detail sheet for a run's best admissible expression.

For each run, pick the expression with the highest hold-out test AUC among those with
<= 4 fitted constants and no transition narrower than 0.20 dex, then report:
  * the expression, its size and its features;
  * train / test residual medians for the 105 and for the faint quartile, before and after;
  * every graded SPARC subset before and after, against its record CI;
  * the displacement distribution over the 153 SPARC rows;
  * S = clip(exp(F),0,1) quantiles on both samples.

Run:  python3 -B sr_detail.py [--run r5]
      python3 -B sr_detail.py --all      -> detail_<run>.txt for every run + detail.txt
"""
import os, sys, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S
import sr_law_eval as E

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def pick(run, num):
    v = num[run]
    cand = [g for g in v["best50"] if g.get("n_const", 99) <= 4 and g.get("width_min", 0) >= 0.20]
    if not cand:
        return None
    cand.sort(key=lambda g: -g["test_auc"])
    return cand[0]


def sheet(run, num):
    HUD, SP = S.load_table()
    rows = HUD + SP
    g = pick(run, num)
    fit = json.load(open(os.path.join(HERE, "fit_%s.json" % run)))
    P("=" * 96)
    if g is None:
        P("run %s: no admissible expression" % run)
        return
    feats = g["feats"].split(",")
    foot = g["foot"]
    X = np.array([[x[f] for f in feats] for x in rows], float)
    fn = E.compile_eq(g["equation"], len(feats))
    with np.errstate(all="ignore"):
        F = np.asarray(fn(*[X[:, i] for i in range(len(feats))]), float)
    if np.ndim(F) == 0:
        F = np.full(len(rows), float(F))
    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    D = np.array([x[Dk] for x in rows], float)
    nu = np.array([x[nk] for x in rows], float)
    Dnew = E.corrected(D, nu, F)
    Sm = E.suppress(F, nu)
    tr = np.load(os.path.join(HERE, "mask_%s.npy" % run))
    isH = np.array([x["sample"] == "HUD" for x in rows])
    isF = np.array([x["sample"] == "SPARC" and x["subset"]["faint"] for x in rows])
    P("run %s (%s footing, split %d, %s loss) -- best admissible expression"
      % (run, foot, fit["split"], fit["loss"]))
    P("  F = %s" % g["equation"])
    P("  nodes %d, fitted constants %d, features used %d, test AUC %.3f (train %.3f)"
      % (g["complexity"], g["n_const"], g["n_feat_used"], g["test_auc"], g["train_auc"]))
    P("  transition widths (dex): " + "  ".join("%s %.2f" % (k, v) for k, v in
                                                g.get("widths", {}).items()))
    P("")
    P("  %-22s %5s %9s %9s %9s %9s" % ("sample", "n", "before", "after", "F med", "S med"))
    for lab, m in (("105 HUDs", isH), ("SPARC all", np.array([x["sample"] == "SPARC" for x in rows])),
                   ("SPARC i60", np.array([x["sample"] == "SPARC" and x["subset"]["i60"] for x in rows])),
                   ("SPARC faint", isF),
                   ("SPARC gas-rich", np.array([x["sample"] == "SPARC" and x["subset"]["gasrich"] for x in rows])),
                   ("SPARC gas-rich faint", np.array([x["sample"] == "SPARC" and x["subset"]["gasrich_faint"] for x in rows]))):
        P("  %-22s %5d %+9.3f %+9.3f %+9.3f %9.3f"
          % (lab, int(m.sum()), float(np.median(D[m])), float(np.median(Dnew[m])),
             float(np.median(F[m])), float(np.median(Sm[m]))))
    P("")
    P("  record CIs: " + "  ".join("%s [%+.3f,%+.3f]" % (s, *S.band(s, foot)) for s in S.SUBS))
    P("")
    P("  train / test residual medians (dex):")
    for lab, m in (("105 HUDs", isH), ("SPARC faint", isF)):
        P("     %-12s before  train %+0.3f  test %+0.3f   |   after  train %+0.3f  test %+0.3f"
          % (lab, float(np.median(D[m & tr])), float(np.median(D[m & ~tr])),
             float(np.median(Dnew[m & tr])), float(np.median(Dnew[m & ~tr]))))
    P("     %-12s F med  train %+0.3f  test %+0.3f" % (lab, float(np.median(F[m & tr])),
                                                      float(np.median(F[m & ~tr]))))
    P("")
    d = Dnew[~isH] - D[~isH]
    P("  displacement over the 153 SPARC rows: median |d| %.3f, 75th %.3f, 90th %.3f, max %.3f"
      % (float(np.median(np.abs(d))), float(np.percentile(np.abs(d), 75)),
         float(np.percentile(np.abs(d), 90)), float(np.max(np.abs(d)))))
    P("  rows moved > 0.10 dex: %d;  > 0.25: %d;  > 0.50: %d;  rms_add %.4f (budget 0.0344)"
      % (int((np.abs(d) > 0.10).sum()), int((np.abs(d) > 0.25).sum()),
         int((np.abs(d) > 0.50).sum()), float(np.sqrt(np.mean(d ** 2)))))
    P("")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=None)
    ap.add_argument("--all", action="store_true")
    a = ap.parse_args()
    num = json.load(open(os.path.join(HERE, "numbers_eval.json")))
    runs = sorted(num) if a.all else ([a.run] if a.run else ["r1"])
    global OUT
    for r in runs:
        OUT = []
        sheet(r, num)
        open(os.path.join(HERE, "detail_%s.txt" % r), "w").write("\n".join(OUT) + "\n")
    if a.all:
        txt = "\n".join(open(os.path.join(HERE, "detail_%s.txt" % r)).read() for r in runs)
        open(os.path.join(HERE, "detail.txt"), "w").write(txt)


if __name__ == "__main__":
    main()
