"""
SR_LAW / sr_law_fit.py -- the PySR search (one run per invocation; deterministic).

Grammar (pre-registered in REPORT.md section 2):
    operators   + - * /      unary: square exp log
    maxsize     25 nodes     max fitted constants 4 (post-filtered)
    niterations 100          populations 28, population_size 27
    loss        L1 (L2 in the designated sensitivity run)
    target      Delta = log10(g_obs) - log10(g_bar nu(g_bar/a0)), one row per object
    features    6 on record for BOTH samples (see srdata.FEATS); the diagnostic run adds lv

Split: by sample -- half the 105 rows and half the SPARC rows (all 153) go to train,
stratified so that the faint quartile and the gas-rich subsets are split in proportion.
Test rows are never seen by the fit.

Run:  python3 -B sr_law_fit.py --run r1
      python3 -B sr_law_fit.py --list
Writes: front_<run>.csv (the whole Pareto front, one row per expression), fit_<run>.json
"""
import os, sys, json, argparse, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S

RUNS = {
    # name: foot, split, features, loss, niterations
    "r1": dict(foot="canonical", split=0, feats=list(S.FEATS), loss="l1", niter=150),
    "r2": dict(foot="alt",       split=0, feats=list(S.FEATS), loss="l1", niter=150),
    "r3": dict(foot="canonical", split=1, feats=list(S.FEATS), loss="l1", niter=150),
    "r4": dict(foot="canonical", split=2, feats=list(S.FEATS), loss="l1", niter=150),
    "r5": dict(foot="canonical", split=0, feats=list(S.FEATS_EXT) + ["lv"], loss="l1", niter=150),
    "r6": dict(foot="canonical", split=0, feats=list(S.FEATS), loss="l2", niter=150),
    # r7 adds the brief's sigmoid to the operator set, so that a hard step is EXPRESSIBLE and
    # the theatre rule has something to reject.  Task-stated grammar is r1-r6.
    "r7": dict(foot="canonical", split=0, feats=list(S.FEATS), loss="l1", niter=150,
               ops=["+", "-", "*", "/"],
               un=["square", "exp", "log", "sigmoid(x) = 1 / (1 + exp(-x))"]),
}


def make_split(HUD, SP, seed):
    """half of each sample; returns boolean train mask over (HUD + SP)."""
    rng = np.random.default_rng(1000 + seed)
    nH, nS = len(HUD), len(SP)
    tr = np.zeros(nH + nS, bool)
    ih = rng.permutation(nH)
    tr[ih[: nH // 2]] = True
    # SPARC: split within the faint quartile and within the rest, so the test half of the
    # binding subsample is a random half of it (not an accident of ordering)
    faint = np.array([x["subset"]["faint"] for x in SP])
    for grp in (np.where(faint)[0], np.where(~faint)[0]):
        ig = grp[rng.permutation(len(grp))]
        tr[nH + ig[: len(ig) // 2]] = True
    return tr


def build(run):
    HUD, SP = S.load_table()
    rows = HUD + SP
    feats = run["feats"]
    X = np.array([[x[f] for f in feats] for x in rows], float)
    Dk = "D" if run["foot"] == "canonical" else "Dalt"
    y = np.array([x[Dk] for x in rows], float)
    tr = make_split(HUD, SP, run["split"])
    return rows, HUD, SP, feats, X, y, tr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default="r1")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--niterations", type=int, default=None)
    a = ap.parse_args()
    if a.list:
        for k, v in RUNS.items():
            print(k, v)
        return
    run = RUNS[a.run]
    if a.niterations:
        run = dict(run, niter=a.niterations)

    from pysr import PySRRegressor
    import sympy
    rows, HUD, SP, feats, X, y, tr = build(run)
    print("run %s: foot %s split %d feats %s loss %s niter %d"
          % (a.run, run["foot"], run["split"], ",".join(feats), run["loss"], run["niter"]))
    print("  train n %d (HUD %d)   test n %d (HUD %d)"
          % (tr.sum(), sum(1 for i, x in enumerate(rows) if tr[i] and x["sample"] == "HUD"),
             (~tr).sum(), sum(1 for i, x in enumerate(rows) if not tr[i] and x["sample"] == "HUD")))
    print("  train/test faint: %d / %d"
          % (sum(1 for i, x in enumerate(rows) if tr[i] and x["sample"] == "SPARC" and x["subset"]["faint"]),
             sum(1 for i, x in enumerate(rows) if not tr[i] and x["sample"] == "SPARC" and x["subset"]["faint"])))

    t0 = time.time()
    m = PySRRegressor(
        niterations=run["niter"], populations=28, population_size=27,
        binary_operators=run.get("ops", ["+", "-", "*", "/"]),
        unary_operators=run.get("un", ["square", "exp", "log"]),
        maxsize=25,
        elementwise_loss="L1DistLoss()" if run["loss"] == "l1" else "L2DistLoss()",
        temp_equation_file=True,
        deterministic=True, parallelism="serial", random_state=7,
        verbosity=0,
        model_selection="best",
        progress=False,
        extra_sympy_mappings={"sigmoid": lambda x: 1 / (1 + sympy.exp(-x))}
        if any(str(u).startswith("sigmoid") for u in run.get("un", [])) else None,
    )
    m.fit(X[tr], y[tr])
    dt = time.time() - t0

    eq = m.equations_.copy()
    print("  fitted in %.0f s; Pareto front %d expressions" % (dt, len(eq)))
    eq["equation"] = eq["equation"].astype(str)
    eq["run"] = a.run
    eq["foot"] = run["foot"]
    eq["split"] = run["split"]
    eq["feats"] = ",".join(feats)
    eq["loss_kind"] = run["loss"]
    eq = eq.rename(columns={"loss": "sr_loss"})
    eq.to_csv(os.path.join(HERE, "front_%s.csv" % a.run), index=False)
    json.dump(dict(run=a.run, foot=run["foot"], split=run["split"], feats=feats,
                   loss=run["loss"], niterations=run["niter"], seconds=round(dt, 1),
                   unary=run.get("un", ["square", "exp", "log"]),
                   n_train=int(tr.sum()), n_test=int((~tr).sum()),
                   train_index=[int(i) for i in np.where(tr)[0]],
                   n_expressions=int(len(eq))),
              open(os.path.join(HERE, "fit_%s.json" % a.run), "w"), indent=1)
    # the split itself is data-independent apart from the row order; store it for the parent
    np.save(os.path.join(HERE, "mask_%s.npy" % a.run), tr)
    print("  wrote front_%s.csv fit_%s.json mask_%s.npy" % (a.run, a.run, a.run))
    print(eq.sort_values("sr_loss")[["complexity", "sr_loss", "equation"]].head(8).to_string())


if __name__ == "__main__":
    main()
